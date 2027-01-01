# Which reverse products can change on the fourfold

Consider a smooth fourfold \(X\) cut out by twelve divisors of positive polar degree on the marked Gaussian \(B\), as in [the determinant construction](SLICE.md). No size assumption on the degrees is needed here. A line \(M\) on \(X\) comes from \(B\) by weak Lefschetz and the exponential sequence. Use the same letter for its extension and its Hermitian class in polar units.

Suppose one of these two products is nonzero in \(H^2(X,\mathcal O)\):
\[
 H^0(M)H^2(-M),\qquad H^1(M)H^1(-M).
\]
For the first, \(M\) is semipositive of rank at most two. For the second, \(M\) has rank at most two. In **both** cases the two classes in the product restrict from \(B\). Here \(-M\) denotes the dual. This locates the section entries and the two-way degree-one arrows that can carry a scalar obstruction between summands. The argument allows all flat twists.

## Exterior test

For a symmetric polarized period tangent \(A\) of the ambient torus, \(X\) also moves to first order. Its equations lift since the ample lines lift and have zero first cohomology. For either product \(w\), naturality gives
\[
                      (N_A M)w=0 .
\]
Indeed the obstruction to lifting a line is its first class contracted with the Kodaira-Spencer class, and this operation on objects commutes with extension classes, with degree two. Apply it to a class from the trivial line to \(M\), whose composite with the opposite class is \(w\). One can also see this by applying the obstruction to the two entries of a triangular extension for a degree-one map. For a section use ordinary functoriality. Only the obstruction on the trivial line needs to vanish. The equation holds in the exterior algebra on the sixteen antiholomorphic forms by weak Lefschetz in degrees two and four, using injectivity in degree four.

Diagonalize \(M\) by a unitary change of coordinates. The span of \(N_A M\) contains each \(e_i\wedge e_j\) with \(m_i\ne m_j\), since the symmetric tangent supported on that pair gives the difference of eigenvalues. A nonzero coefficient \(w_{ab}\) thus forces **all fourteen** remaining eigenvalues to agree. Every pair disjoint from \(a,b\) tests that same coefficient separately. Conversely any such coefficient is allowed by this exterior test. In particular the only possible dimensions for the exterior nullspace are 0, 1, 15 and 120.

For the degree-one products the repeated value must be zero. If it is nonzero, choose the sign of \(M\) with fourteen negative eigenvalues. On the abelian variety a line with \(N\) negative eigenvalues has no cohomology below \(N\), by the index computation after a splitting isogeny. In the Koszul resolution of the restriction the term in position \(-j\) still has at least fourteen negative eigenvalues after subtraction of the polar twists. Its first possible total degree is at least \(14-j\ge2\). Hence there is no first cohomology for that sign on \(X\). Once the repeated value is zero, all terms with \(j>0\) have the same lower bound for **both** signs. The first cohomology groups restrict isomorphically. In the nonflat case both signs must have negative index at most one, including zero.

## An extra condition for a section

Take a section \(g\) giving \(w=gu\ne0\) and let \(D\) be its divisor. If there are no zeros, the line is trivial. Otherwise \(w\) restricts to zero on \(D\), by the exact sequence of the section. Its conjugate holomorphic form pulls back to zero on a resolution of every component of the reduction of \(D\). For \(p=2,3\) integrate
\[
                i^{p^2}\alpha\bar\alpha\,\theta^{3-p}
\]
over \(D\), with multiplicities, for holomorphic \(p\)-forms from \(B\). The resulting forms are positive semidefinite, and the first has the nonzero null vector \(\bar w\). After pushing to \(B\) the diagonal entries on the exterior basis are, up to a fixed positive factor in each degree,
\[
                            \sum_{i\notin I}m_i,\qquad |I|=p .
\]
This follows from \([X]\) being a positive multiple of \(\theta^{12}\). For a null pair \(I\) the sum outside is zero. Enlarge it by one index. The triple inequalities force every outside eigenvalue to be nonpositive, hence all are zero. Triples containing just one of the pair force the other eigenvalue to be nonnegative. This gives the stated semipositivity. In this case the earlier Koszul lower bounds for the terms of negative position are two for \(M\) and four for \(-M\), so sections and reverse degree-two classes restrict isomorphically.

These bounds are sharp. Pull back a degree-one effective line from an elliptic factor, or a product of two such lines. Top Serre pairing on those factors gives the desired section return, wedged with a spare scalar form in the rank-one case. Opposite signs on two different elliptic factors give the two degree-one classes with nonzero return by the same pairing. For rank zero use scalar forms. [Verifier 82](verify_82_returns.py) checks all 231 eigenvalue multiplicity patterns and the triple test, including the false survival of an indefinite tail if one uses only pairs. See [the receipt](receipts/82_returns.json).

## Application to the common list

Try an equal-rank determinant \(E\to V\) from [the common list](COMMON.md) split into lines. Allow individual polar twists on both sides, retaining polar determinants, and assume transverse rank strata and ample determinant difference as in the slice construction. A difference \(M\) of two entries is a scalar shift of a hyperholomorphic Hermitian form. Nonzero eigenvalues of the latter occur in opposite pairs. A fourteenfold zero of \(M\) forces the shift to vanish, since a nonzero eigenvalue could not have that multiplicity before shifting. Semipositivity then forces \(M=0\). Thus the diagonal terms of the reverse equation come only from identical line types.

Take the trace at each such type. If its multiplicities on the two sides are \(a,b\), cyclicity in the two multiplicity spaces gives
\[
                         (a-b)(o_M+\lambda)=0 ,
\]
where now \(M\) denotes the type itself, and \(\lambda\) is the common scalar from the [reverse equation](SLICE.md). Hence all types of nonzero signed multiplicity must have the same obstruction. In particular a pair of oppositely signed slopes occurring with nonzero signed multiplicities forces that obstruction to vanish. A split determinant with a single polar source and positive twists of hyperholomorphic lines on the target has zero reverse contribution even entry by entry. For such a determinant the individual obstructions must vanish.

The degree-one test gives back just the ambient rank-two steps or identical types for these hyperholomorphic lines, after dropping the polar twists. This concerns returns to the same line. Products between different endpoints can still change. For the determinant, intermediate bundles that are not sums of lines can also carry reverse classes. These are reasons to retain the stable regular input intact in a two-sided trial.
