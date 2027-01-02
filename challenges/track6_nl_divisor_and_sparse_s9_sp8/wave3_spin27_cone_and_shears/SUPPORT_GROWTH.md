# Fixed surfaces can force unbounded cancellation

There is a fixed union \(T\) of smooth surfaces on the central fourfold
with all the following properties.

* After a fixed multiplier the point-jet classes have **compatible**
  integral lifts with support in \(T\), with fixed signed generic
  multiplicities at the center.
* For every choice of perfect representatives supported in \(T\) of the
  required nonzero primitive character, the sum of their central generic
  lengths in [the signed test](SIGNED_SURFACE.md) tends to infinity with
  the order. Even the maximum at a surface tends to infinity.
* For any fixed compatible supported classes as in the first assertion,
  their trace functionals over the full formal disk have **infinite
  matrix rank** on the monomials. The series for a generic quadratic of
  [the one-function test](QUADRATIC_MOMENTS.md) is irrational over the
  function field. Thus even the required orders of determinant recurrences
  tend to infinity, with the nilpotent coefficients retained.

The second assertion allows different classes at different orders as
long as the central signed character is the prescribed one. The third
assertion concerns the compatible classes themselves, independently
of how their complexes are written.

## Choosing the surfaces

On \(B=E_i^{16}\) write \(T_1,T_2\) for the polar classes of its first two
elliptic factors. Put \(L=T_2-T_1\) and use the functional
\[
                 \lambda(x)=\int_X\theta L x .
\]
Every central second character \(x\) of an ordinary perfect class over
\(A\) satisfies \(\lambda(x)=0\). Indeed by [the first-order calculation](DEGREE.md)
\(\theta x\) is proportional to \(\theta^3\) and \(L\) is traceless. This
holds additively for perfect complexes since they admit resolutions by
bundles on the projective family. On the other hand
\[
           \lambda((\theta+T_1)^2)=2t^{12}14!>0,
\]
where the twelve cuts have degree \(t\). Take all the ample classes in
[the fixed support construction](FIXED_SUPPORT.md) sufficiently close
in direction to \(\theta+T_1\). Then
\(\lambda([S_{ij}])>0\) at **every** surface. This proves the first
assertion and prevents any nonzero effective surface cycle supported
on this union from being the specialization of an ordinary class.

## An elementary finiteness argument

Fix a projection as in [the signed calculation](SIGNED_SURFACE.md) avoiding
\(T\). First consider the compatible classes. Their traces give polynomials
\(s_\alpha\) over \(A\) by completeness. Write \(R=A[x,y]\) for a chart of
the plane. If \(g\in R[z]\) vanishes on the central \(T\) in this chart,
then for each \(j\) there is \(N(j,g)\) with
\[
                    s(g^n f)\in\mathfrak m^j R
        \qquad(n\ge N(j,g),\ f\in R[z]).                              \tag{1}
\]
Indeed at that fixed order take any one representative. A power of \(g\)
annihilates each of its finitely many cohomology modules on the affine
chart. A higher power then vanishes as a morphism of the complex by
induction on the truncation triangles. This gives the same assertion
for the traces of the class. There is no uniform choice of representative
in this argument.

Suppose the joint matrix had finite rank over the field of fractions.
The construction by finitely many columns in [the signed proof](SIGNED_SURFACE.md)
gives the finite algebra
\[
     B_R=R[z]/\{b:s(bf)=0\text{ for every }f\}\ \lhook\joinrel\longrightarrow R^q
\]
as modules. It is supported in \(X'\) since the equations of \(X'\) lie
in the ideal. These algebras glue over chart intersections by homogeneity,
or by taking the closure of their common generic algebra. The algebra
has positive generic rank. The nonzero central cycle gives a nonzero
central functional by interpolation.

All geometric points of its special fiber belong to \(T\). Indeed in
the injection above, (1) puts \(g^n\) in \(B_R\cap\mathfrak m^j R^q\)
for sufficiently large \(n\). This intersection lies in
\(\mathfrak m B_R\) for sufficiently large \(j\), by Artin-Rees. Directly,
the graded module of these intersections is a submodule of the free
module over the Rees ring of \(\mathfrak m R\) of rank \(q\), hence is
generated in bounded degree. This proves nilpotence of \(g\) modulo
\(\mathfrak m B_R\).

Take any closed reduced component dominating the plane. Its generic
geometric points with weight one define a nonempty unordered tuple.
It extends by integrality over the normal plane, and every point at
the center lies in \(T\). For the latter claim, an equation vanishing on
the component holds in every slot generically, so the section factors
through its closed symmetric product. Now [the ordered cover argument](SURFACE_NORMS.md)
gives an ordinary class with nonzero effective central surface cycle on
\(T\), contrary to the sign of \(\lambda\). This proves infinite rank.
By [the quadratic calculation](QUADRATIC_MOMENTS.md), the series cannot
be rational. For each proposed degree a minor is nonzero in the limit,
hence stays nonzero at every sufficiently high order. This proves the
third assertion.

## Arbitrary representatives with bounded generic lengths

Suppose there were a sequence with lengths bounded by \(D\) in total
degree, with no compatibility hypothesis. Only finitely many signed
generic cycles on \(T\) are possible. Fix one by passing to a subsequence.
At every central generic projection point the minimal complex has total
rank at most \(D\). For any equation \(g\) of the central union, its
action modulo the maximal ideal is nilpotent on this complex, whose
central differential is zero. Hence the \(D\)-th power of an arbitrary
chain representative has entries in \(\mathfrak m\). We obtain (1)
at all available orders \(j\le h\) with the **uniform** \(N(j,g)=Dj\).
This membership extends over each chart by localization modulo
\(\mathfrak m^j\).

Use the countable equations of [the signed proof](SIGNED_SURFACE.md)
with the fixed central cycle and the joint rank bound \(D^2\). Include
(1) for the finitely many equations of \(T\) per chart, all monomials
\(f\) and all \(j\), with the just established exponents. The resulting
limit would be a nonzero functional of finite matrix rank satisfying
(1). The same argument gives a contradiction. Since there are only
finitely many surfaces of fixed positive degrees, the maximum unweighted
length at one of them must also tend to infinity. This proves the
second assertion.

These are lower bounds on the cost of insisting on this support. They
do not imply divergence of the maximal slope over **all** representatives
of \(5+y_h|_X\). Even a class with a genuine ordinary lift can have
unbounded cost after forcing its support into a union with this sign
property.

[Check 204](receipts/204_support_growth.json) uses explicit ample classes
and tests every ordered pair for the strict sign, including the traceless
polar control. It also verifies a sequence of congruence matrices where
the exponent in (1) must grow.
