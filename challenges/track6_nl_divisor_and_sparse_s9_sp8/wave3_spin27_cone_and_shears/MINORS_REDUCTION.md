# Two small matrices decide the entire test

Assume first the polynomial character
\(\operatorname{ch}=r\sum c_j(a/r)^j Z^j/j!\), where
\(c_0=c_1=1,\ a>0\). Write \(G\) for the scaled matrix of
[all 12,870 minors](MINOR_GRAM.md). Then \(G\succeq0\) holds
**if and only if** both matrices
\[
 M_0=(B_{ij}c_{i+j})_{i,j=0}^4,\qquad
 M_1=(O_{ij}c_{i+j+1})_{i,j=0}^3
\]
are positive semidefinite. Here \(B\) is given in
[the first calculation](MINOR_GRAM.md) and
\[
 O=\begin{pmatrix}
 1&1&1&1\\
 1&5/3&7/3&3\\
 1&7/3&24/5&42/5\\
 1&3&42/5&231/10
 \end{pmatrix}.
\]
Every passing matrix has rank at least **4,840**. If both small
matrices are positive definite the rank is **4,862**, in particular
for every rational character of rank five that passes the
[even test](RANK_FIVE_TEST.md). Thus in the latter case a stable
realization would have at least 4,862 independent classes in
\(\operatorname{Ext}^8(E,E)\). The statement concerns that Ext
degree, not the rank of the bundle.

For a sum of projectively flat bundles with slopes \(h_S\) of the
real symmetric chart, each distinct \(S\) contributes one outer
product to \(G\), with the rank of that summand as weight before
normalization. Hence the first bound gives at least 4,840 distinct
slopes in this chart for a polynomial equality character. There is
no bound of one on the contribution of an arbitrary hyperholomorphic
bundle. Nor does this positive matrix test construct any arrows.

## Necessity

The even combinations were computed in the first calculation.
For the odd ones use \(T=\operatorname{tr}S\) and
\[
 a_{IJ}=\mathbb E[T\det S_{IJ}],\quad
 d_i=\sum_{|I|=|J|=2i+1} a_{IJ}^2,\quad
 P_i=\frac1{d_i}\sum_{|I|=|J|=2i+1} a_{IJ}\det S_{IJ}.
\]
Then \(\mathbb E[T^2]=192\),
\[
 d=(4608,5308416,2123366400,271790899200),\qquad
 192\mathbb E[P_iP_j]=O_{ij}.
\]
These follow by the same row expansion and covariance recurrence
as for the even minors. The extra factor on the pairing is
\(c_{i+j+1}\). This gives \(M_1\succeq0\). All the \(c_j\) are
strictly positive. Indeed the principal minors on rows \(0,i\) in
the two small matrices bound \(c_{2i}\) below by \(c_i^2/B_{ii}\)
and \(c_{2i+1}\) by \(c_{i+1}^2/O_{ii}\) for \(i>0\). Apply the
bounds in increasing order starting at \(c_2\).

## Sufficiency and a rank certificate

Separate even and odd sizes. Opposite parities have zero pairing.
For parity \(p\) form the constant matrix
\[
 D_{IJ,KL}=
 \frac{\mathbb E[\det S_{IJ}\det S_{KL}]}{R_{ij}},\qquad
 R=B\ (p=0),\quad R=O\ (p=1),\qquad
 |I|=2i+p,\quad |K|=2j+p.
\]
Both constant matrices are positive semidefinite, of ranks 2,434
and 2,406. Here are reproducible details of the finite calculation
in [check 224](verify_224_minors_reduction.py), with
[all dimensions and ranks](receipts/224_minors_reduction.json).

* Symmetry of \(S\) allows unordered pairs, leaving 6,563 rows in
  total. Label the eight coordinates by the group \(\mathbb F_2^3\).
  Conjugation by its diagonal characters and its translations
  changes each Pauli word only by a sign. Hence the Gaussian law
  and \(D\) are invariant. The diagonal characters first separate
  eight blocks indexed by the xor of all elements of \(I\) and
  \(J\), counting both lists.
* Translation by \(t\) replaces every index by its xor with \(t\),
  with the two sorting signs multiplied. It preserves the preceding
  block index. For each orbit and character \(\lambda\) project a
  single representative by summing the eight translates with signs
  \((-1)^{\lambda\cdot t}\). Discard zero projections. The rest
  give a basis since each orbit contains each allowed character
  exactly once. An entry between two projected representatives is
  eight times the pairing of the first representative with the
  second projection. Only the latter pairing is needed.
* This gives 128 rational matrices. Clear denominators positively.
  At each positive pivot \(a\) replace the trailing block \(C\) by
  \((aC-vv^t)/b\), where \(v\) is the rest of the pivot column and
  \(b\) the last positive pivot, initially one. Check exact division,
  reject a negative pivot, and skip a zero pivot only on a zero
  residual row. The numbers of positive pivots by xor block are
  \[
     (362,296,296,296,296,296,296,296),\qquad
     (346,296,296,296,293,293,293,293).
  \]
  A negative two by two determinant and a zero diagonal with a
  nonzero residual row are both rejected.

The desired matrix on each parity is the entrywise product of
\(D\) and \(M_p\) repeated according to the minor sizes. If
\(M_p=\sum v v^t\), this product is the sum of the congruences of
\(D\) by the diagonal matrices repeating \(v\) in the same way.
It is positive semidefinite. Since all diagonal entries of \(M_p\)
are positive, an orthogonal change in the list of vectors allows
the first vector to have every entry nonzero. Indeed each forbidden
zero removes a proper hyperplane from the choices of a first
direction. That congruence alone has the full rank of \(D\).
Summing the two lower bounds proves the claim.

## Exact rank in the interior

If \(M_p\) is positive definite one can first subtract a small
positive multiple of the identity and keep it positive. The
contribution of the identity is the block diagonal of \(D\) by
minor size. Conversely the kernel of each such diagonal block lies
in the kernel of the entire pairing when extended by zero, since
\(D\) is positive semidefinite. Thus it suffices to count the
independent symmetric minors of each size.

The dimension in size \(k\) is
\[
 d(k)=\binom8k^2-\binom8{k-1}\binom8{k+1}.
\]
For the upper bound, use exterior variables \(x_i,q_i\) in dimension
16. The substitution \(x_i=\sum_j S_{ij}q_j\) kills the symplectic
form \(\sum_i x_i q_i\). Multiplication by this form injects exterior
degree six into degree eight, contributing the subtracted dimension
in bidegree \((k,8-k)\). For the lower bound take increasing lists
with \(i_a\le j_a\) at each position. The excluded pairs are counted
by exchanging the initial segments through the first prefix with
more \(J\) entries than \(I\) entries. This gives a bijection with
pairs of sizes \(k+1,k-1\). For an included pair the diagonal term
of the determinant uniquely maximizes the sum of weights \(ij\) of
the variables \(S_{ij}=S_{ji}\), by strict rearrangement. These
leading monomials are distinct since sorting each matched pair
recovers the two lists. This gives independent polynomials, hence
independent Gaussian vectors as the density is positive everywhere.

The dimensions are \(1,36,336,1176,1764,1176,336,36,1\), totaling
\(12870-\binom{16}6=4862\). Merely identifying each minor with its
transpose overcounts by 1,701. For rank five the leading odd
determinants of orders two, three and four have degrees two, four
and eight in \(h\). Their Sturm variation counts at both \(29/50\)
and \(37/50\) are \(1,1,3\), respectively, and the determinants
are positive at \(2/3\). This open positive region contains the
whole interval of the even test. [Check 225](receipts/225_minor_ranks.json)
gives the exact polynomials, the dimensions and a rejected value
\(h=7/8\).

## Averaging without the polynomial assumption

At equality any character is invariant under the \(D_5\) algebra of
[the relation proof](RELATIONS.md). The spatial quaternion units
\(IIJ,IJX,IJZ\) act on both blocks. Their unit quaternions commute
with the lowerings and preserve the metric, the two blocks, the
symplectic pairing and the projected map \(A\). Thus their action
on the test is by unitary changes of the word spaces. This is a
calculation on constant tensors and requires no irrational torus
map. The averaged test remains positive semidefinite.

Under these quaternions the dimension 27 of middle invariants
decomposes into the irreducible dimensions \(17,9,1\).
In fact the weight multiplicities at \(0,2,\ldots,16\) are
\(3,2,2,2,2,1,1,1,1\), as one gets by pairing the two spin
exterior powers in [the invariant count](verify_27_singlets.py).
In particular the averaged character is polynomial in \(Z\), as
also follows directly from [the color count](receipts/27_singlets.json).
All other degrees already have this form by the same count and
duality. Both small inequalities and the positive coefficient
conclusions therefore hold for the averaged coefficients at every
rank. Averaging can increase rank. The 4,840 count for an
individual symmetric list requires the polynomial hypothesis.
