# A positive matrix on all the minors at trace equality

Suppose a finite irreducible square-zero system has
\(c_1=0,\operatorname{ch}_2=aZ,\ a>0\), with the hypotheses of
[the trace theorem](TRACE_BOUND.md). Write \(r\) for its total rank.
There is a positive semidefinite matrix on **all** pairs of subsets
\(I,J\subset\{1,\ldots,8\}\) with \(|I|=|J|\). It has
\(\binom{16}8=12870\) rows before any linear dependencies.
The entries are determined by the character. There is no assumption
that the summands have symmetric slopes or even projectively flat
curvature.

Here is a small consequence. When the character has the form
\[
       \operatorname{ch}= r\sum_{j=0}^8 c_j(a/r)^j Z^j/j!,
                     \qquad c_0=c_1=1,                               \tag{1}
\]
the following matrix is positive semidefinite:
\[
   \boxed{\quad (B_{ij}c_{i+j})_{0\le i,j\le4}\succeq0,\qquad
 B=\begin{pmatrix}
 1&1&1&1&1\\
 1&7/4&5/2&13/4&4\\
 1&5/2&31/6&9&14\\
 1&13/4&9&441/20&231/5\\
 1&4&14&231/5&154
 \end{pmatrix}.\quad}                                                 \tag{2}
\]
The \(c_j\) in (1) are coefficients, distinct from the Chern classes
denoted by \(c_j(E)\). Only the corresponding character terms are
needed for a principal submatrix. In particular
\[
        c_2\ge 4/7,\qquad c_4\ge (6/31)c_2^2,\qquad
        c_6\ge(20/441)c_3^2,\qquad c_8\ge c_4^2/154 .
\]
The second of these excludes rank four by [the Chern calculation](RANK_FIVE_TEST.md).
Condition (1) holds automatically at equality in ranks through seven,
by that argument. In higher ranks there may be other invariant terms
in the middle. We do not assume (1) there when using the full matrix
on the subsets.

## One projection supplies primitivity in degree eight

Use `the stability implication`
to work on an actual stable hyperholomorphic bundle \(E\) of the
given character. All seven \(o_j\) vanish in its ordinary Ext algebra
by the trace theorem with \(b=0\). Work in the unitary version of
[the second marking](CUBE.md), dividing the displayed chart change
there by \(\sqrt8\). This is just a choice of constant unitary
coordinates. Write the two blocks of the holomorphic forms \(P\)
as \(P_1,P_2\) and the antiholomorphic ones \(Q_1,Q_2\).
The first two matrices of the seven are
\[
                  -iX\otimes I_8,\qquad J\otimes I_8 .
\]
Their complex span includes the map \(A:P_1\to Q_2\) equal to the
identity on the eight coordinates, zero on \(P_2\). Thus \(o_A=0\).
The symplectic form \(F\) of the trace calculation uses one scalar
letter of each block \(Q_1,Q_2\).

Let \(w\) be a product of eight letters, each either a scalar from
\(Q_2\) or an Atiyah translation \(z_i\) for a coordinate of \(P_1\).
Write \(k\) for the number of translations. Its harmonic representative
is **primitive**. To prove this, take any Ext class \(u\) of degree
six. The tensor
\[
                \sigma_k(u)\in\Lambda^k P\otimes\Lambda^{k+6}Q
\]
of the trace calculation is killed by \(N_A\), by insertion of \(o_A\).
Every component with more \(P_1\) letters than \(Q_2\) letters vanishes.
Indeed \(N_A\) replaces one \(P_1\) by the corresponding \(Q_2\).
In the orthonormal exterior basis
\([N_A^\dagger,N_A]\) counts \(P_1\) minus \(Q_2\). A vector killed
by \(N_A\) has nonpositive pairing with that commutator. Apply this
to each count separately, since distinct counts have distinct
target counts.

For the top coefficient of \(\operatorname{tr}(wu)F\), one needs
all \(k\) input letters in \(P_1\). The \(8-k\) scalar letters and
one from \(F\) leave room for just \(k-1\) occurrences of \(Q_2\).
So this coefficient is zero for every \(u\). Contraction by the
symplectic bivector preserves harmonicity, by the Laplacian argument
in the trace proof. Equivalently by Serre duality the preceding
vanishing says \(Fw=0\) in harmonic degree ten. In middle degree this
is precisely primitivity by symplectic linear algebra.

On these degree-eight products the pairing
\[
                    (w,w')\longmapsto\nu_8(w(w')^\natural)
\]
is positive semidefinite. Indeed for primitive harmonic forms it is
the integrated Hermitian inner product. Expanding in a paired unitary
basis gives the Pfaffian pairing, as in [the triple proof](TRIPLES.md).
All terms contracting within a single primitive factor vanish. The
cross terms give the Hermitian determinant with sign
\((-1)^{8\cdot7/2}=+1\), with coefficient matrices paired by trace
against adjoints. In particular this positivity applies to arbitrary
linear combinations of the products. The proof of primitivity used
only the projected lowering, without imposing a color condition on
an arbitrary Ext class.

## Reading the entries on scalar test forms

Write \(q_{2,j}\) for the scalar letters of the second block and use
\(x_j=i z_j\) in the first block. For increasing subsets define
\[
       w_{IJ}=\operatorname{sgn}(J,J^c)\,
                     x_{i_1}\cdots x_{i_k}\prod_{j\notin J}q_{2,j}.
\]
Here the sign sorts the two concatenated increasing lists. Every entry
of their pairing is a linear functional on the component of the
character with index \(|I|+|I'|\). Indeed quaternionic adjunction
takes the translations to the paired translations with a fixed sign,
and the trace of the resulting product is a coefficient of that
character by the trace identity. This statement includes index zero.
The scalar tests below compute the signs without changing the
coefficient algebra of the actual bundle.

Take the formal curvature with spatial real symmetric matrix \(S\)
and opposite blocks, namely
\[
             h_S=-i p^t(X\otimes S)q .
\]
For this scalar test the letter \(x_i\) is \(\sum_j S_{ij}q_{2,j}\).
Thus \(w_{IJ}\) evaluates to \(\det S_{IJ}\) times the scalar volume
of the second block. Its product with the paired volume gives the
unit top coefficient in this degree. The functional on \(e^{h_S}\)
is exactly
\[
                            \det S_{IJ}\det S_{I'J'} .                  \tag{3}
\]
This can equally be checked on the integral slopes first and extended
as a polynomial identity. It uses the actual hyperholomorphic
conjugation of the trace theorem.

Use the 36 real symmetric Pauli words of length three. Give their
independent centered Gaussian coefficients variance 3 on
\[
                     III,\ XII,\ ZII,\ JJI,\ JXJ,\ JZJ
\]
and 1 on the other 30. Then \(\mathbb E(h_S^2)/2=Z\) by
[the target calculation](verify_09_limit.py). Consequently
\(\mathbb E e^{h_S}=e^Z\) by the finite Gaussian moment identities.
The expectation here is just a computation of character entries.
Under (1) divide the pairing by \(r\) and scale the words by
\((r/a)^{|I|/2}\). Its entries become the expectations of (3)
times \(c_{(|I|+|I'|)/2}\) at even total size, and zero at odd
total size.

## Five linear combinations

For \(j=0,\ldots,4\) put
\[
    m_{IJ}=\mathbb E\det S_{IJ},\qquad
    d_j=\sum_{|I|=|J|=2j}m_{IJ}^2,\qquad
    P_j(S)=\frac1{d_j}\sum_{|I|=|J|=2j}m_{IJ}\det S_{IJ}.
\]
Both orders of a nondiagonal pair are counted. Take the same linear
combinations of the scaled \(w_{IJ}\). Then
\[
  (d_0,d_1,d_2,d_3,d_4)=(1,1152,552960,117964800,8493465600),
                       \qquad \mathbb E[P_iP_j]=B_{ij}.
\]
This is (2). All numerical identities are computed in
[check 222](receipts/222_minor_gram.json) by the following recurrence.

Represent a word by two masks \(a,b\) with entry
\((-1)^{a\cdot x}\) from row \(x\) to column \(x\mathbin{\rm xor} b\)
for indices numbered from zero. Two entries have covariance zero
unless their displacements \(b\) agree. For equal displacements use
the sum of the products of the two signs times the listed variances.
Expand a determinant along its first row. Pair the resulting entry
with each possible entry in the remaining minor or in the other
determinant by the Gaussian pairing rule. Delete the paired row and
column with cofactor sign, and recur on the two smaller minors.
The empty product has expectation one. Every monomial containing an
unpaired displacement contributes zero. In particular the mean of
a single minor can vanish by the xor condition before recursion.
Dropping the second order of off-diagonal pairs in \(P_1\) changes
the first lower bound from \(4/7\) to \(54/97\).
