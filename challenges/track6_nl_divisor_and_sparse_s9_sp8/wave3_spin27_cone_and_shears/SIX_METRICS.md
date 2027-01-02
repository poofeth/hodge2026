# Six metric directions already suffice in ranks through five

Let \(G\) be one of the stable hulls in
[the varying metric argument](CENTRAL_ENERGY.md), with at least
six active metric directions. **At rank at most five it is a
bundle.** The hypothesis means that the fixed holomorphic hull
admits the indicated invariant connections for all sufficiently
small changes in the six-dimensional space. Its first character
may be nonzero.

Rotate to the first six spatial Clifford letters. Such a real
rotation is enough for this local argument, since it is given by
linear combinations and exponentials of the real brackets.
The six matrices and \(J_0\) still have no proper invariant complex
space. Indeed the first six generate the full spatial algebra, and
a color line cannot carry the prescribed quaternionic conjugation.
This proves isolation of singularities and excludes bad directions
of their tangent cones as in [the seven-metric proof](CONE.md).
That proof now gives a common polystable bundle on \(\mathbb P^{15}\)
of degree zero, invariant under the complex Lie group generated
by these directions.

Only five of the letters are needed for the final representation
calculation. The product \(D=g_0\cdots g_4\) is a real skew
orthogonal complex structure on the spatial real eight-space.
The five \(g_j\) and their ten products of length two commute
with \(D\), and have trace zero on each of its complex eigenspaces.
Indeed their traces and their traces multiplied by \(D\) are zero.
These 15 compact generators are independent on the positive
eigenspace, since vanishing of a real combination there implies
vanishing on its conjugate. They generate \(\mathfrak{su}_4\).
Thus each stable degree-zero projective summand is \(SU(4)\)
equivariant by the determinant argument of the cone proof.

Restrict to the projective three-space of the positive eigenspace
with one color vector fixed. The stabilizer is \(U(3)\), acting
on the standard quotient bundle \(Q\) with character \(4-e^{-x}\),
where \(x\) is the hyperplane class. In dimensions at most five the
only irreducible representations of \(SU(3)\) are the trivial, the
standard and its dual, by the dimension formula
\((a+1)(b+1)(a+b+2)/2\). Consequently the homogeneous restriction
splits smoothly as lines and at most one twist of \(Q\) or its dual.
Here a determinant power shifts the twist by an integer.

For \(Q(t)\) the first character and twice the second character
have coefficients
\[
                 1+3t,\qquad -1+2t+3t^2=(t+1)(3t-1).
\]
Dualizing only reverses the first sign when the whole twisted
bundle is dualized. The second coefficient can be negative only
for \(t=0\), when it is \(-1\). Then the line pieces must offset
a first degree of absolute value one, and their squares add at
least one. Thus the entire second character is nonnegative.
The projective connection is flat and the putative singularity
removes as before. At rank six the restriction \(Q\oplus Q^\vee\)
would defeat this particular sign argument.

We also record the first classes available with five, six or
seven active generators. If \(M\) is Hermitian, quaternionically
invariant as a line curvature, and anticommutes with the first
\(k\ge5\) generators, then
\[
                            M\in\sum_{j\ge k}\mathbb R\,i g_j .
\]
To check this, expand in the tensor words of length four, multiplying
skew words by \(i\). Each word is a simultaneous sign vector for
the conjugations and for the quaternionic condition. Testing the
256 choices leaves exactly the indicated axes.
[Check 228](receipts/228_six_metrics.json) gives these lists, the
matrix dimensions and the numerical Chern test.
