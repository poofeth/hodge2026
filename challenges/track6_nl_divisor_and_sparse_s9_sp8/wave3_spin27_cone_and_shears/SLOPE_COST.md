# A quadratic sufficient thickness in the surface slope

Use the setting of [the finite neighborhood test](FINITE_TUBE.md).
The following numerical implication requires no presentation of
the bundle or of a point scheme. At one fixed normal thickness
\(n\) take the stated bundles over arbitrarily high period
orders or over the entire period ring. Assume the ambient second
character condition there and trivial determinant.

Write \(L\) for the very ample twist unit on \(S\), \(H=\int_S L^2\),
\(K_S\equiv\kappa L\) and \(\delta=\int_S c_2(F)/H\), where
\(F\) is the central rank \(r\) bundle on \(S\).
Here \(\kappa>0\) and \(\chi(\mathcal O_S)>0\) by adjunction
and the complete intersection formula on the abelian variety.
Normalize slopes by \(H\).
For an upper bound \(M\) on \(\mu_{\max}(F)\) put
\[
\begin{split}
 w&=\left\lceil\sqrt{r^3 M^2+4|\delta|}\right\rceil,\qquad
 q=w+\lceil\kappa\rceil+3,\\
 U&=r(2q+1)(Hq+1),\\
 B&=\left\lceil 2U+H|\delta|+rH\kappa^2/8\right\rceil,\\
 N(M)&=4r\big(3(q+B)+1\big)+2d-3 .
\end{split}
\]
Then
\[
           \boxed{\quad n\ge N(M)
             \ \Longrightarrow\ \text{the ordinary class criterion}.\quad}
\]
The criterion gives the [integral return on point jets](GAUSSIAN_PROJECTOR.md)
with a possible fixed multiplier. In particular it gives bounded
rank-five representatives there.

For fixed geometry, rank and character this bound is
\(O((1+M)^2)\). Thus a family on the normal boxes over the whole
period ring with \(M=o(\sqrt n)\) would suffice. Conversely if
the ordinary criterion fails, every such family satisfies
\(M\ge c_0\sqrt n-c_1\) for constants \(c_0>0,c_1\) depending
only on the fixed data. The [explicit rank-two construction](RECTANGULAR.md)
has linear growth. [The linear lower bound](POINT_COST.md) still
requires its additional assumptions on the central intersections.

**There are two different orders.** This result does not replace
the unbounded period orders at the chosen \(n\) by a single period
jet of length \(n\). In particular it does not assert the displayed
lower bound for arbitrary representatives of the original joined
classes indexed only by \(h\).

## Proof

The initial spread of slopes is at most \(rM\) since the degree
is zero. On a very general smooth \(C\in |L|\) the spread is at
most \(w\) by the one-step restriction inequality used in
[the fourfold bound](VANISHING.md), with normalized discriminant
\(2r\delta\). All slopes of \(F,F^\vee\) on \(S,C\) therefore
lie between \(-w\) and \(w\).

Apply the following estimates to \(D=F\) and
\(D=F^\vee\otimes K_S\). On \(S,C\) the maximal slopes are
at most \(w+\kappa\). Thus there are no sections at twists
\(j<-q\). At \(-q\le j\le q\), restricting to the curve and
summing from \(-q\) gives
\[
             h^0(S,D(j))\le\sum_{u=-q}^q r\big(H(q+u)+1\big)=U .
\]
Here one may twist down by points on the curve until the maximal
slope is negative. By duality the same upper bound applies to
\(h^2\) in this interval. Riemann-Roch on the surface gives
\[
          \chi(S,F(j))=
                r\chi(\mathcal O_S)+rHj(j-\kappa)/2-H\delta .
\]
Consequently \(h^1\le B\) throughout the interval for both
choices of \(D\), using \(j(j-\kappa)\ge-\kappa^2/4\).

For \(j\ge q\), second cohomology vanishes on \(S\) and first
cohomology vanishes on \(C\), by duality since
\(K_C\equiv(\kappa+1)L|_C\). Thereafter first cohomology on
the surface drops strictly until zero, by the pencil argument
of [the restriction proof](VANISHING.md). Explicitly, equality
from \(j-1\) to \(j>q\) lifts every section of \(D(j)|_C\).
Two sections of \(L\) without common zero on the curve then
generate the next space by multiplication, using vanishing
of first cohomology on \(C\) at \(j-1\). This repeats, so
equality can occur only at zero by eventual vanishing.

It follows that
\[
         \rho=q+B+1,\qquad
         C_{\rm sum}=(2q+1)B+B(B-1)=B(B+2q)
\]
suffice for [the sum estimate](TELESCOPE.md). Indeed \(F(\rho)\)
is zero-regular and generated. The positive tail of first
cohomology totals at most \(B(B-1)/2\), as does the negative
tail by the second choice of \(D\). Since
\(\sqrt{C_{\rm sum}}\le B+q\), the displayed \(N(M)\)
suffices.

[Check 241](receipts/241_slope_cost.json) checks the surface
sums and tails, the sufficient integer orders and the growth
at large slopes. The samples use small formal intersection
numbers to test the arithmetic.
