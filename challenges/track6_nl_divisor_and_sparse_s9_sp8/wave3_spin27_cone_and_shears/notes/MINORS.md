# How many distinct slopes would equality require?

In the real symmetric chart every nonzero equality case with projectively flat vertices needs **at least 3,521 distinct spatial matrices**. The ranks of copies of a single matrix contribute to its weight and cannot be counted as extra matrices. This holds also if one obtains the equality of characters and their full horizontality from [the one-direction argument](DIRECTIONS.md). There is no degree bound on the entries of the matrices. The proof uses positivity of the weights and the second through tenth characters. It does not assume a color symmetry of the given list.

## The moment space

Use the rescaling in [the fourth-character calculation](FOURTH.md). Let \(S\) denote a random real symmetric matrix in the finite list, with probabilities proportional to the ranks. The slopes are \(H\otimes S\) in normalized units. Let \(G\) be a centered Gaussian in the same space, with independent coefficients on the symmetric Pauli words. Their variances are 3 on \(I,C_1,\ldots,C_5\) and 1 on the other 30.

Write \(V_k\) for the space of \(k\)-minor polynomials on symmetric eight by eight matrices and \(V_0\) for constants. A product \(p q\), \(p\in V_i,\ q\in V_j\), is a linear combination of \((i+j)\)-minors of the slope. Just use the first block for one minor and the opposite block for the other. Thus its expectation is determined by the normalized character of index \(i+j\). In particular the Gram of a list of minor polynomials has rank at most the number of distinct matrices, by evaluation at the atoms.

The [invariant count](RELATIONS.md) implies that every odd character is zero. In exterior degrees \(4k\) other than 16 the invariant space is a line. Above the middle this also follows by duality. Every \(Z^k\) for \(0\le k\le8\) is nonzero. Indeed the Gaussian mean exponential is \(e^Z\) by the [covariance calculation](../receipts/09_limit.json) and Wick expansion. For each \(k\), a nonzero \(k\)-minor has strictly positive Gaussian second moment. Consequently, except when \(i+j=8\), the expectations are
\[
 \mathbb E[p(S)q(S)]=
  \begin{cases}
    \alpha_k\,\mathbb E[p(G)q(G)]&i+j=2k,\\
    0&i+j\ \text{odd}.
  \end{cases}                                                     \tag{1}
\]
Here the normalized rescaled character of index \(2k\) is \(\alpha_k Z^k/k!\), with \(\alpha_0=\alpha_1=1\), \(4/7\le\alpha_2=12\rho/11\le12/11\).

For \(U=\mathbb C^8\), the character of \(V_k\) is the difference of the characters of
\[
   \Lambda^k U\otimes\Lambda^k U,\qquad
   \Lambda^{k+1} U\otimes\Lambda^{k-1} U
\]
using the orthogonal action on spatial indices. Indeed the first space maps onto the minors. Moving one exterior index from the first factor of the second space to the second factor gives a relation. Alternating over the \(k+1\) indices cancels by symmetry of the matrix. This moving map is injective. On the exterior algebra of \(U\oplus U\) the reverse map is its adjoint and their commutator, reverse times forward minus forward times reverse, acts by the degree difference, here 2. Thus the dimension is at most
\(\binom8k^2-\binom8{k+1}\binom8{k-1}\). For the reverse bound take row and column lists \(i_1<\cdots<i_k,\ j_1<\cdots<j_k\) with \(i_l\le j_l\). The diagonal monomial has unique largest weight with variable weight \(ij\) on the symmetric entry \(S_{ij}\), by strict rearrangement. These leading monomials are distinct. Counting the pairs gives the stated dimension, checked for all degrees used below. This also proves the character assertion.

## A first check through degree three

Use the even minor spaces of orders 0,2 and the odd ones of orders 1,3. The [first reader](../receipts/14_minors.json) shows that these alone require 1,543 slopes. It also gives the necessary inequality
\[
                         \alpha_3\ \ge\ \tfrac35\alpha_2^2 .          \tag{2}
\]
Here are details useful for checking the constants independently. For the Gaussian, projection of a linear Pauli coefficient onto \(V_3\) explains a fraction \(3/5\) of its squared norm on the six axes of variance 3, and \(2/5\) on the other 30 axes. Different axes have different sign characters, so the projection Gram is diagonal. The reader computes this by exact Schur elimination. By (1) the cubic Gram is scaled by \(\alpha_3\) and the cross block by \(\alpha_2\). Since the cross block is nonzero, \(\alpha_3>0\). The Schur complement is nonnegative exactly when (2) holds. The odd rank is therefore at least \(1176+30\), with six further dimensions unless (2) is tight.

For the even ranks, take \(D\) of the fourth-character calculation. The Gaussian identities are
\[
  \mathbb E[D(G)p(G)]=21\,\mathbb E p(G)\quad(p\in V_2),\qquad
  \mathbb E[D(G)q(G)]=30\,\mathbb E q(G)\quad(q\in V_4).
\]
The reader verifies these on the minors by Wick expansion, including 251 unordered fourth minors with nonzero mean. Thus the projection of 1 onto \(V_2\) in the actual list is \(D/(21\alpha_2)\). The even rank is \(336+1\) except at \(\alpha_2=4/7\), when \(D=12\) on the list. At this endpoint the second identity gives \(30\alpha_3=12\alpha_2\), so \(\alpha_3=8/35>3\alpha_2^2/5\). The two rank losses cannot coincide.

## Resolving the middle degree by color

The color group of unit quaternions commutes with the \(D_5\) action. In the second chart it acts on the spatial eight-space by the units generated by IIJ, IJX and IJZ. Its action on the list is conjugation on \(S\), preserving the six high-variance axes and the Gaussian law. Its complex spatial representation has four copies of the two-dimensional standard representation. Use spin \(l\) for the \(2l+1\) dimensional irreducible of this color group. In particular this is a different index from the Clifford grades in the trace tests.

There are 27 invariants for \(D_5\) in exterior degree 16. They split as **one copy each of color spins 0, 4 and 8**. To check, the two identical half-spin copies have color torus weights \(1,-1\). At color weight \(16-2j\) take the Weyl alternating sum on \(\Lambda^{16-j}\) of one half-spin copy times \(\Lambda^j\) of the other. The counts for \(0\le j\le8\) are \(1,1,1,1,2,2,2,2,3\). Subtract adjacent weight multiplicities to get the assertion. In particular the invariant under both groups is the line spanned by \(Z^4\).

Define \(\alpha_4\) by the color average of the normalized rescaled eighth character. The color-averaged probability law satisfies (1) in every degree. We will use it to infer scalar inequalities only. For the **original** law any failure of (1) at \(i+j=8\) is linear and color equivariant in the two extra components of spins 4 and 8. This follows directly from the map sending minors of the two opposite blocks to character coordinates. In particular (1) still holds on any pair of spins whose sum is less than four.

The color dimensions of the minor spaces are as follows. Each entry includes the representation dimension.

| Minor order | Spin 0 | Spin 1 | Spin 2 | Spin 3 | Spin 4 |
|---:|---:|---:|---:|---:|---:|
| 2 | 56 | 180 | 100 | 0 | 0 |
| 3 | 126 | 630 | 350 | 70 | 0 |
| 4 | 210 | 840 | 600 | 105 | 9 |
| 5 | 126 | 630 | 350 | 70 | 0 |

The table follows by the character difference above. Use \(\binom4p\binom4{k-p}\) for weight \(2p-k\) in \(\Lambda^k U\). The [color reader](../verify_15_color.py) recomputes the table and both counts of \(D_5\) weights and dimensions.

### Subspaces on which the middle character is known

For an even subspace use all of \(V_2\), spins 0 and 1 of \(V_4\), and two dimensions in each of the 120 copies of spin 2 of \(V_4\). The last choice can be made so that the spin-4 error vanishes on every pair. To justify this, model spin 2 by real traceless symmetric three by three matrices, with the trace metric. Model spin 4 by harmonic quartics, or fully symmetric trace-free four-tensors. The projection from two copies of spin 2 to spin 4 is unique up to scale by the elementary tensor rule for \(SU(2)\). Indeed its highest weight is the sum of the two highest weights and occurs once. The extra middle character thus acts on each pair of copies by a scalar times the same bilinear form \(P\) on the five-space. It is contraction with a single real symmetric trace-free four-tensor. The real form here follows also by using the real minor moments and real orthogonal representations.

This \(P\) has a two-dimensional totally isotropic subspace. If nonzero, write its spectral expansion with orthonormal traceless symmetric matrices \(A_i\) and eigenvalues \(c_i\). Tracelessness of the four-tensor gives both \(\sum c_i=0\) and \(\sum c_i A_i^2=0\). Every \(A_i^2\) has trace 1 and squared norm \(1/2\), by the degree-four trace identity for three traceless eigenvalues. If just one eigenvalue is negative, its matrix square is a convex combination of positive-side squares of that same norm. Strict convexity forces all these squares to be equal. Their common positive semidefinite matrix has trace 1, and the traceless matrices squaring to it span a space of dimension at most two. In fact for three distinct eigenvalues each such matrix is diagonal in its basis. For two equal eigenvalues the spectrum is \(a,a,1-2a\) with \(a=1/6\) or \(1/2\) by the norm. At \(1/6\) the two-dimensional block must have equal signs to cancel the last entry. At \(1/2\) it is traceless in that block. Three equal eigenvalues are impossible. So in the one-negative case the positive space has dimension at most one and the kernel has dimension at least three. The same argument applies with signs reversed. In all remaining cases pair two positive and two negative eigenvectors with appropriate scales. This proves the assertion. Use the same isotropic two-space in each copy. The spin-8 part never enters on these subspaces.

For the odd subspace use spins 0, 1, 2 of \(V_3\), spins 0, 1 of \(V_5\), and four dimensions of each of the ten spin-3 copies in \(V_3\). The only possible error is between spins 3 and 1. Their highest spin is 4, again with multiplicity one. The fixed spin-4 component therefore gives, up to scalar, one map from a seven-space to a three-space. Use any common four-space in its kernel. In either parity the chosen subspace can depend on the actual list. This step avoids assigning the larger support of a color average to the original list.

## The two Gram bounds

For \(V_i,V_j\) write \(A,B\) for their Gaussian self Grams, \(C\) for their cross Gram. The [second reader](../receipts/15_color.json) checks the positive semidefiniteness and loss of rank relative to \(\operatorname{rank}A+\operatorname{rank}B\) of
\[
                  \begin{pmatrix} A&C\\ C^t&\gamma B\end{pmatrix}.
\]
It gives \(\gamma=150/217\) with loss 1 for \(i,j=2,4\), and \(\gamma=49/72\) with loss 6 for \(3,5\). Both constants are sharp. On independent polynomial bases \(A,B\) are positive definite and every vector in the kernel has a nonzero second component unless it is zero. Thus decreasing the scalar fails. On redundant generating lists the two diagonal kernels simply carry through.

On the color-averaged law the cross coefficients are \(\alpha_3,\alpha_4\) respectively. The first is positive by (2), so \(\alpha_4>0\) by the first Gram. The second then gives \(\alpha_5>0\). Rescaling the two blocks to the displayed form gives the necessary bounds
\[
  \frac{\alpha_2\alpha_4}{\alpha_3^2}\ge\frac{150}{217},
  \qquad
  \frac{\alpha_3\alpha_5}{\alpha_4^2}\ge\frac{49}{72}.
\]
On the original subspaces (1) holds with these same coefficients. The unrestricted positive semidefinite forms lose at most 1 and 6 ranks. Restricting cannot increase the kernel dimension when working on polynomial bases. The even rank is at least \(336+210+840+240-1=1625\). The odd rank is at least \(126+630+350+40+126+630-6=1896\). The two subspaces are mutually orthogonal by odd-character vanishing. This gives the claimed **3,521** bound.

## How to reproduce the Gram calculation

A spatial Pauli word \(P(a,b)\) has entry \((-1)^{a\cdot i}\) in row \(i\), column \(i\mathbin{\mathrm{xor}} b\), with bit strings of length three. Use \(a\cdot b=0\) for symmetric words. The covariance of entries of \(G\) is the sum of the 36 corresponding products weighted by the variances. For the first reader, expand one determinant in its first row and pair the chosen entry with each of the remaining rows of either determinant in turn. Signs are cofactor signs after each deletion. For the second reader put the two minors on disjoint diagonal blocks of \(\operatorname{diag}(G,G)\). Fix the first row, pair it by Wick with another row and use the alternating difference of the two possible column matches. Recurse on the smaller determinant with those rows and columns removed. Only one match is possible between different blocks.

Both Grams split by conjugation signs of the Pauli words. The diagonal sign sector is the exclusive or of all row and column indices. For each such sector take the orbits under simultaneous bit translations in rows and columns, identifying a minor with its transpose. Project an orbit representative by the signed sum of its eight translates, remembering the signs of the sorting permutations. The projected Gram, up to positive scaling, is obtained by summing translates on just one argument because these projections are self-adjoint idempotents after division by eight. The 64 sectors are exhaustive. For each sector the reader eliminates positive diagonal entries by integer Schur complements and requires every zero diagonal to have zero row. It records both ranks and their joint loss. Decreasing either displayed bound by \(10^{-6}\) fails the check already in the trivial sector.
