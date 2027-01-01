# A curved determinant forces eleven occupied grades

A nonzero equality case on real reflection slopes would require, on a minimal generic support, **a region of directions where the graded test needs at least 11 occupied levels**. This applies even with matrix loops and additional arrow labels. The mechanism is that the weights only have linear chamber hyperplanes, whereas the signatures used in [the graded test](GRADING.md) can change across a curved hypersurface.

## The finite set of linear chamber hyperplanes

From [independent variation](DIRECTIONS.md) take an inclusion-minimal nonzero subdimension vector admitting a solution of the curved equation on a Zariski dense set of active parameters. There is such a vector because the family is finite. Solubility is constructible, so holds on a nonempty Zariski open set. Delete the finitely many proper closed exceptional sets supporting solutions on smaller nonzero vectors. On the remaining open set every solution on the chosen vector is irreducible. Real directions there can be chosen with rationally independent entries, so this fixed sublist has zero first character, all its characters are horizontal, and its second character is a nonzero multiple of \(Z\). In this application every slope is nonzero.

Consider the finite arrangement of all nontrivial hyperplanes
\[
             \sum_i m_i'\theta_i(a)=0,\qquad 0\le m_i'\le m_i
\]
for integral subdimensions of this list. In any open chamber choose a generic real parameter and a graded \(f\) given by [minimization](GRADING.md). The very same \(f\) is stable for the weights throughout this chamber because all nonzero signs persist. A subrepresentation giving an identically zero weight is excluded already at the initial parameter. The moment equation can be solved by multiplicity changes at every point. The grading remains the same. To see this directly, take the grading spaces orthogonal initially and minimize using just block-diagonal changes within the grades. The coercivity proof still holds. The moment is itself block diagonal in the grading, so the equation is the full equation. In particular the same occupied grades at each vertex must satisfy all the signature constraints throughout the chamber.

## Why the two-plane signature has to change

Use the two-plane angle parameter \(\lambda\) from [the layer test](LAYER_MASSES.md). Since the two weighted sums of \(\lambda,\lambda^2\) are 160 and 80, some plane \(W\) in the minimal list satisfies \(0<\lambda<1\). Choose orthonormal spatial vectors \(v,w\) on this plane. In five-vector notation let
\[
       x_j=v^t C_jv,\qquad y_j=w^t C_jw,\qquad z_j=v^t C_jw.
\]
Their real Gram matrix is
\[
          \begin{pmatrix}1&1-2\lambda&0\\
                          1-2\lambda&1&0\\ 0&0&\lambda\end{pmatrix}.
\]
This follows from the quaternionic projector identity and polarization of the Hopf norm. Its determinant is \(4\lambda^2(1-\lambda)>0\). Thus \(X=x\cdot a,\ Y=y\cdot a,\ Z'=z\cdot a\) are three independent linear coordinates and the binary restriction has determinant
\[
                             XY-(Z')^2.
\]
The locus \(X>0,\ Y=(Z')^2/X\) cannot lie in finitely many proper hyperplanes. For instance put \(X=1\), vary \(Z'\) and the two free coordinates, and observe that no nonzero homogeneous linear functional vanishes identically on this parametrization. Choose a point off the arrangement. In the same open chamber there are generic parameters on both sides of the hypersurface. The signatures of \(C|_W\) are 2 and 0 there.

Normalize the smallest occupied grade to zero and write \(h\) for the largest. At this very same vertex every occupied grade \(j\) lies in both intervals
\[
                       [6,h-2]\quad\text{and}\quad[4,h-4].
\]
Thus \(h\ge10\). If \(h=10\), \(W\) must lie wholly in grade 6. Near the negative branch the corresponding single grade at width ten is 4, possibly in a different chamber. Connectivity of the combined raising and lowering system implies no intervening grade is empty. Equivalently a gap would give a direct sum decomposition of \(f\), precluded by strict weight stability. The claim is about a chamber that must exist, and does not require width ten in every chamber.

## A version for general rank-two changes

For projectively flat hyperholomorphic vertices of arbitrary slopes let \(P_i(a),N_i(a)\) be the two inertia indices over the quaternions of the real obstruction on one copy of vertex \(i\). Use the sign convention of the graded test. A complex-rank-two change is supported on one quaternionic line. On its orthogonal complement the restrictions of the two obstructions agree, since the change of their skew matrices is obtained by applying the lowering to the changed mixed form. Explicitly the Hermitian difference is proportional to the anticommutator of a skew quaternionic generator and a skew quaternionic rank-one map. Compression kills both terms. Interlacing shows that each index changes by at most one. Loops preserve the indices. From a positive direction at a vertex one needs a nonzero incoming entry from the preceding grade. A negative direction needs an outgoing entry. Following these steps gives, for every occupied grade there,
\[
      j\ge \sup_{a\ \text{in chamber}}P_i(a),\qquad
      h-j\ge \sup_{a\ \text{in chamber}}N_i(a).
\]
The two suprema can come from different parameters. They recover the reflection bound since there the two indices are \(4+\sigma,4-\sigma\).

[Verifier 20](../verify_20_chambers.py) checks the polarized identities, the rank of the quadratic determinant and the grade intervals. Its [receipt](../receipts/20_chambers.json) includes rational crossings at \(\lambda=16/25\). These illustrate the two signatures. The open-chamber conclusion uses the general polynomial argument, so no knowledge of the actual finite arrangement is required.
