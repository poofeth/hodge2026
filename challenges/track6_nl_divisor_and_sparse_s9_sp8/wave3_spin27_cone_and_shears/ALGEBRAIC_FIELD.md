# An algebraic ground field for the projected point jets

The [point jets of the tower](TOWER.md) on the abelian variety can be
defined over \(k=\overline{\mathbb Q}\) after one fixed multiplier and
a common scale change of the seven coordinates. This matters for
[the surface calculation](POINT_MOTION.md), which uses **absolute**
differentials. The assertion concerns the projected classes. There is
no need to descend the analytic choices of the original six-plane
bundles or of a particular joining.

## The formal period chart

Use the algebraic model of the elliptic curve with complex multiplication
by \(i\) and the marked product over \(k\), with a full level structure
of level at least three. The two eigenvectors of multiplication by
\(i\) on its first algebraic de Rham cohomology can be chosen over
\(k\). Under comparison they become nonzero complex multiples of the
two marked Hodge vectors. Use the same vectors on every copy of
the elliptic curve and the same rational color change on the second
half as in [the trace chart](TRACE_BOUND.md). The multiples on the
two halves are thus single constants, one for each half.

On the completed smooth moduli space at this point trivialize first
de Rham cohomology by the Gauss-Manin connection with this initial
frame. This is defined over \(k\). Flatness gives compatibility of the
coefficient recursions and the recursion in positive total degree
only divides by positive integers. The holomorphic subbundle gives
a graph in the Lagrangian Grassmannian. This graph gives formal local
coordinates, by the universal Kodaira-Spencer isomorphism, as in
[Andre, Section 2.1](https://arxiv.org/pdf/1606.03691). Equivalently,
after comparison with complex coefficients this is the ordinary
locally marked Siegel period chart, hence the Jacobian over \(k\)
was invertible. The symplectic pairings of the frame vectors are
constant by horizontality.

Use the seven-dimensional linear graph of the marked \(g_j\) in these
coordinates. Its equations are over \(k\), and comparison with the
given graph merely scales all seven parameters by the same nonzero
ratio of the two initial constants. Consequently the formal abelian
family is the scalar extension of one over
\(A_k=k[[t_0,\ldots,t_6]]\). Here and in comparing the two charts we
mean completed scalar extension, or equivalently extension at every
finite point jet. A symmetric relative polarization line can be chosen
over \(A_k\), by the etale torsor of symmetric representatives after
rigidifying. Additional ample cuts used below can be chosen over this
ring, by generation and smooth Bertini at the center. If a different
family of cuts was fixed over \(\mathbb C\), the assertion on the
ambient product requires no change of those cuts. The result on
thickened cuts below uses choices over \(A_k\) unless specified.

## Descending the projected classes

Let \(c\) be the rational distinguished central class with character
\(Z\) of [the descent proof](DESCENT.md). It exists over \(k\), by the
same symmetric divisor products on the Gaussian elliptic curve.
All divisor coefficient computations are in the same rational
marking of the central cohomology. Alternatively apply the verified
line identity for \(Z\) and project to Adams weight two. Equality and
the multiplication eigenvalue on the center follow from the distinguished
cycle theorem used in that proof over the algebraically closed field
\(k\), or by base change and specialization of a rational equivalence.

Use the very same ambiguity and obstruction sequences of that proof
over \(A_k\). The pro-comparison is over \(\mathbb Q\) there as well.
The weight-four part of the obstruction injects into the relative
truncated de Rham groups. These groups are extensions of free modules
of ranks 8,960 and 1,820, with base change on the two pieces. In
particular the map on their inverse limits to the complex calculation
is injective by coefficient extension. The obstruction of \(c\) is
zero after that extension. It is zero over \(A_k\) as well.

We give the integral detail because separate denominator clearings
at the different orders would lose the assertion. Use
\(\widehat K_k=\operatorname{holim}_h K(\mathcal B_{A_k/\mathfrak m^h})\)
and the analogous complex group. The zero boundary just proved gives
a rational lift in \(\pi_0\widehat K_k\otimes\mathbb Q\). Indeed use
the relative homotopy limit over the center. Its possible extra term
in degree minus one is the first derived limit of the relative
degree-zero groups. In weight two this term is killed by the ambiguity
polynomial \(P(T)\) of [the descent proof](DESCENT.md) with \(P(16)=1\),
where \(T=[2]^*\). Thus an obstruction with eigenvalue 16 which is
zero at every finite stage is zero in the limit. The rational weight
calculation on the relative terms is valid integrally tensored with
\(\mathbb Q\) outside the limit as in [the tower](TOWER.md), by
unique divisibility of the nilpotent relative groups. We use the
functorial rational weight-two summand of spectra from
[Elmanto and Morrow, Theorems 4.13 and 4.14](https://arxiv.org/pdf/2309.08463#page=25),
as in the tower.

Choose a lift in Adams weight two and use the polynomial \(U(T)\)
of [the normal comparison](NORMAL_JETS.md) on it. Since \(T-16\) of the lift
belongs to the relative image, \(U(T)\) gives an actual eigenvector
of eigenvalue 16. The relative limit annihilator includes the
first derived limit in degree zero, as checked in the tower. The result
after scalar extension equals the normalized projected lift there,
since their difference is in that same relative image and \(U(16)=1\).

Multiply by \(b\) and clear this **one** denominator over \(k\).
The scalar extension of the resulting integral class agrees with a
multiple of the complex integral lift up to one torsion element of
\(\pi_0\widehat K\). Kill that discrepancy by a single further integer.
To handle determinants use multiplication pullback over both fields.
For an integral lift \(x\), the rational eigenvalue gives
\(s(T-16)x=0\) for one \(s>0\). Thus \(2\cdot168s\) kills all the
determinant lines in the additive Picard convention, by the theorem
of the cube as in [the Gaussian projection](GAUSSIAN_PROJECTOR.md).
For the original determinant corrections over \(\mathbb C\) take the
sixteenth power of such an exponent as in that proof. This gives integral compatible rank-zero determinant-trivial classes
over \(k\) with complex values exactly \(m y_h^0\) on every point jet,
for one \(m>0\).

[Check 212](receipts/212_algebraic_field.json) tests the two frame
changes, the multiplication polynomials on the possible relative
weights and the two different determinant exponents.
