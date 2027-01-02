# Two frames with all but one column in common

This is a way to use [the closed fraction proof](CLOSED_RESIDUE.md)
in **every rank**. It avoids smoothness and local generation
requirements on the ideal of maximal minors.

Let \(D\) be a Cartier divisor in a smooth variety \(W\) over a
characteristic-zero field. Write \(D_j\) for its \(j\)-th power
thickening. Take a rank \(r\) bundle \(G\) on \(D_n,\ n\ge3\).
Suppose \(r+1\) sections give matrices \(A,B\) of \(r\) columns,
with the same first \(r-1\) columns. Write
\[
                         f=\det A,\qquad g=\det B .
\]
Suppose their common zero set on \(D\) has codimension at least
two, with \(D\) integral. In the application \(D\) is smooth.
Assume the determinant line and these two sections extend to
\(W\), with \(f,g\) regular in sequence at their common zeros.
In fact all calculations before extending the numerator take
place just on the thickenings.

Then on \(D_{n-1}\) the second character of \(G\), computed
with ambient two-forms, is represented, up to the overall
boundary sign, by the following local cohomology fraction
\[
                  \tfrac12\operatorname{tr}(P\wedge Q),\qquad
              P=dA\, A^{-1},\qquad Q=dB\, B^{-1}.                     \tag{1}
\]
It has denominators \(f,g\) just to the first power. Its derivative
is zero as a fraction on \(D_{n-2}\), with the squared denominators.
The same calculation works with several normal powers as in
the box proof. Relative or ordinary differentials can be used.

## The class

Use local frames of \(G\) and write the matrices in those frames.
Differentiation from order \(n\) to \(n-1\) is well defined with
values in the ambient forms. If the frame coordinates change by
a matrix \(h\) on the left, \(P\) changes to
\(hPh^{-1}+dh\,h^{-1}\), and the same holds for \(Q\).
Hence the traces in (1) differ by terms with single denominators
only. The adjugate formula shows that multiplying by \(fg\)
gives a regular numerator with the twist \((\det G)^2\).
Modulo \(f,g\) these numerators glue.

For the precise boundary calculation express all matrices in
one frame on an overlap. Denote by \(c_{ij}\) the common additive
change of \(P_i,Q_i\) to \(P_j,Q_j\). It is a representative
of the Atiyah cocycle up to sign and
\(c_{ik}=c_{ij}+c_{jk}\). Write juxtaposition for products with
the exterior signs. The difference of the traces before dividing
by two is
\[
                     \operatorname{tr}(c_{ij}Q_i)
                                -\operatorname{tr}(c_{ij}P_i).
\]
The trace of \(c_{ij}^2\) is zero. The two displayed terms lift
to the two single-denominator summands. On a triple overlap the
boundary of either term, taken before the subtraction, is
\[
              \operatorname{tr}(c_{jk}c_{ij})
                              =-\operatorname{tr}(c_{ij}c_{jk}).
\]
This is the two-step boundary in the fraction resolution. It
is also the boundary in the two-section Koszul resolution since
the lifts have only first powers as denominators. Thus (1) gives
the half trace of the cup square with the indicated convention
on the sign. The formula uses no assumption about how far the
first \(r-1\) columns may drop in rank at the common zero set.

## The derivative

After losing a second normal order, \(dP=P^2,\ dQ=Q^2\), so
\[
  3d\,\operatorname{tr}(PQ)
       =\operatorname{tr}\big(P^3-Q^3-(P-Q)^3\big).
\]
The matrix \(P-Q\) kills each common column, since both actions
give the differential of that column. Where the denominators are
inverted we can conjugate by \(A\) to make the first \(r-1\)
columns zero. The trace of its cube is then the cube of one
one-form, hence zero. The two remaining terms have single
denominators and disappear in local cohomology. In particular
the differentiated numerator of the fraction vanishes modulo
\(f^2,g^2\) by the regular sequence calculation of
[the extension proof](CLOSED_RESIDUE.md). Unrelated frames need
not have this property.

Suppose the available sections generate off codimension at least
two on \(D\). Then general choices meet the codimension condition
above. At a point of generation the first \(r-1\) columns dropping
rank imposes at least two conditions. When those columns have full
rank, the two last columns each impose one condition independently.
The dimension estimate for the incidence of points and tuples of
sections gives the assertion.

[Check 238](receipts/238_frame_residue.json) tests the boundary
and the cubic formula, including a pair of unrelated two by two
frames with cubic coefficient \(-8664\). It verifies the incidence
codimensions through rank 19.
