# The nonzero quiver equality case has rank at least five

For the stable realization of [trace equality](TRACE_BOUND.md) with
\(\operatorname{ch}_2=aZ,\ a>0\), write
\[
           \operatorname{ch}_4=\frac {a^2}r h\,\frac {Z^2}2 .
\]
Then \(r\ge5\). If \(r=5\), the following strict bounds hold:
\[
                  0.586945065817<h<0.731106764962 .                    \tag{1}
\]
These are bounds on the character of a stable hyperholomorphic bundle
or the total character of the irreducible system in the question.
They are not bounds on arbitrary bundles on the fourfold. They do
not by themselves apply to a sheaf with isolated singularities.

## Higher characters in small rank

The full character is invariant by the two sets of lowerings and
upperings in [the relation proof](RELATIONS.md). Through character
index seven the only terms are the scalar and the multiples of
\(Z,Z^2,Z^3\). This also follows for every stable realization from
the proof there. These powers are nonzero, for instance by
[the minor calculation](MINOR_GRAM.md). At rank through seven this
forces (1) of that calculation through index sixteen. Indeed Newton
identities first give the Chern classes as multiples of the corresponding
powers through index seven, all odd ones zero. All later Chern classes
vanish by rank. Returning to characters gives the assertion.

Use the coefficients \(c_j\) of that calculation, so \(c_2=h\).
At ranks two and three the fourth Chern class vanishes and \(h=r/6\),
violating \(h\ge4/7\). A line cannot have the indicated characters.
At ranks four and five the total Chern polynomial is
\[
         1-aZs^2+a^2Z^2(1/2-3h/r)s^4 .
\]
The zero fifth Chern class follows from the odd characters above.
Put \(u_0=2,\ u_1=1\) and
\[
       u_j=u_{j-1}-(1/2-3h/r)u_{j-2},\qquad
       c_j=\frac{2 j! r^{j-1}}{(2j)!}u_j\quad(j\ge1).
\]
This is just the power sum recurrence for the two factors of the
displayed quadratic in \(aZs^2\). In particular
\[
              c_4=\frac{36r h^2+12r^2 h-r^3}{1680}.
\]

At rank four,
\[
               c_4-\frac6{35}h^2=-\frac3{35}(h-2/3)^2 .
\]
But the principal minor on the zeroth and fourth **minor sizes**
in the positive matrix requires \(c_4\ge(6/31)h^2\). This contradicts
\(h\ge4/7\), even at the maximum of the ratio. Hence rank four fails.

## The exact rank-five interval for the five tests

In rank five let \(\Delta(h)=\det(B_{ij}c_{i+j})_{0\le i,j\le4}\)
using the explicit rational matrix \(B\) of
[the minor calculation](MINOR_GRAM.md). There are exactly two roots
\(h_-,h_+\) of \(\Delta\) in \([4/7,\infty)\). The matrix is
positive definite between them and has negative determinant outside
them in this range. Neither root is rational. The coefficient \(h\)
is rational by the rationality of the character and the marked
nonzero powers of \(Z\). Thus the exact allowed interval for this
test on rational values is \(h_-<h<h_+\).

Here are details for reproducing the endpoints. The degree of the
determinant is ten. Divide out its positive rational content. The
leading coefficient is nonzero modulo 17 and no residue modulo 17
is a root, so a rational root is impossible. At the arguments
\[
      4/7,\quad
      \frac{586945065817}{10^{12}},\quad
      \frac{586945065818}{10^{12}},\quad
      \frac{731106764961}{10^{12}},\quad
      \frac{731106764962}{10^{12}},\quad +\infty
\]
the variations of the Sturm sequence are \(4,4,3,3,2,2\).
The smaller leading determinants have degrees \(0,1,3,6\)
and are positive between the two outer decimal bounds. The
[exact calculation](receipts/223_rank_five_test.json) includes
the power sums, the primitive integral polynomial, a positive
instance at \(h=2/3\) and a negative determinant at \(h=3/4\),
which passes the earlier fourth-character tests. A positive
matrix alone does not give a bundle.
