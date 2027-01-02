# A quadratic point cost without generality assumptions

Use the [one-equation test](ONE_POLE.md) and the same dimensions
\(d=4,16\), with \(p=d-2\) normal directions and
\(H=\int_Y c_1(L)^d=\int_S c_1(L)^2\).
At one normal order \(n\ge7\) put
\[
      m=\left\lfloor\frac{n-4}3\right\rfloor,\qquad
      \lambda_n={n+p-1\choose p},\qquad
      D_*(n)=\frac{h^0(Y,L^m)}{\lambda_n}.                            \tag{1}
\]
The numerator uses the central variety. Let the input on the
neighborhood over a period jet be a signed list of finite relative
complete intersections as in that test. Its two-form class with
ambient forms must be the restriction of an ambient class whose
central value is (1) of [the period return](SUPPORTED_PERIODS.md).
For example one can prescribe the ambient K-class. Let \(D\)
be the sum of the lengths on the reduced central surface, counting
a scheme once regardless of its nonzero rational weight.

If \(D<D_*(n)\), the [ordinary class criterion](GAUSSIAN_PROJECTOR.md)
follows for a sufficiently high period order, specifically
\(\log h>C(m+1)^d\) from the period return. In particular this
works if such inputs exist at arbitrarily high period orders with
that one \(n\). It also works with just one generic period line.
There is no condition on general position, the number of sets,
their degrees as ambient intersections or even reducedness. It
is sufficient that the finite schemes locally have two regular
equations cutting out finite schemes on the reduced surface.

Conversely if the ordinary class criterion fails, every such
high-order input satisfies
\[
         D\ge D_*(n)=\frac{H}{d(d-1)3^d}\,n^2+O(n).
\]
Here and below the lower bound is conditional. The proof cannot
be used to deduce that the ordinary class fails. The exponent
two matches [the construction](RECTANGULAR.md) over the whole
period ring, even though that construction prescribes exact
integral classes on separate powers. For comparison,
[the unconditional linear slope lower bound](POINT_COST.md)
requires general auxiliary pairs on the central thickness and
already holds at first order in the periods.

## Restriction to the ideal power

Use the scheme defined by the \(n\)-th power of the surface
ideal. An input on the separate powers restricts to this scheme.
For a local pair of equations as in the statement, the layers
of its quotient for this filtration are copies of the quotient
on the surface tensored with the conormal symmetric powers.
Indeed filter the two-term Koszul resolution of the pair, including
its degree-zero term. On each associated graded layer the
resolution is exact away from degree zero, by regularity on the
surface. Thus the Koszul complexes restrict without higher
homology. The quotient is finite flat over the Artin period jet
by the relative regular sequence criterion on the surface and
the filtration. Its rank there is its central surface length
times
\[
                         \sum_{j=0}^{n-1}{j+p-1\choose p-1}
                                   =\lambda_n .
\]
This conclusion also holds for a pair given in separate
coordinates on an initial box, by first restricting those equations.

## The one nonzero equation

Restrict to the generic period line of the return argument.
Evaluation on the whole list is a matrix of free modules over
\(K[x]/x^h\) with \(h^0(Y,L^m)\) columns and \(D\lambda_n\)
rows, by higher vanishing for the positive twist. More columns
than rows leave a primitive kernel vector by Smith form. That
is, the section \(f\) it describes is nonzero on the center and
vanishes on every finite scheme over the entire jet and normal
neighborhood. A residue field dimension count alone need not
lift a central kernel vector. The matrix argument supplies a
possibly different vector that does lift.

Now \(3m+4\le n\), so [the single pole](ONE_POLE.md) and
[the period return](SUPPORTED_PERIODS.md) apply. This proves
the implication. Riemann-Roch gives
\(h^0(Y,L^m)=Hm^d/d!+O(m^{d-1})\). Dividing by
\(\lambda_n\) gives the claimed coefficient. On the fourfold
it is \(H/972\). The same comparison using a box with all
separate powers would cost a factor of \(p!\).

## Consequence for an extension by a line

Suppose the entire jet has a bundle of rank two with
\[
                0\to L^w\to G\to I_P(-w)\to0,\qquad w>0 ,
\]
where \(P\) is a finite relative complete intersection locally
as above. Suppose its K-class has the required ambient origin.
Tensoring a finite point scheme by a line does not change its
K-class over this local Artin base. The point class therefore
has the same origin up to a polar term and a sign. For fixed
normalized second Chern number \(\delta\) on the surface,
\(D/H=w^2+\delta\). Thus failure of the ordinary class criterion
would force
\[
                       w\ge\frac{n}{\sqrt{d(d-1)3^d}}-O(1).
\]
Here \(w\) is the exact maximal slope in units of \(L\), since
the quotient on the surface is torsion-free of rank one. The
normal neighborhood and the high period order are both needed.

[Check 249](receipts/249_point_threshold.json) verifies the
lengths in both filtrations, the leading coefficients, the
strict cutoff for a nonzero kernel and a failure of the same
matrix assertion with several parameters.
