# Lifting the individual components from one central box

Suppose the central points on the **whole normal box** are known
to come from fixed subvarieties. Then at a sufficient fixed
thickness the lifting problem for the weighted points implies
actual embedded lifts of **each** subvariety to the same period
order. There is no loss of normal thickness as the period order
grows. This improves [the first-order test](VELOCITIES.md).
In contrast to [the closed residue test](CLOSED_RESIDUE.md),
there is no need to give equations through the deformed graphs.

Use the projective family \(\mathcal Y\), \(L\), \(p\), \(S\)
and \(Z_n\) of those tests. Let \(T_i\) be a fixed list of \(q\)
distinct integral normal subvarieties of dimension \(p\) on the
center \(Y\). They meet \(S\) transversely in their smooth loci
and have disjoint intersections there. Require pairwise intersections to have
codimension at least two on each component. Choose the extra coordinate \(s_0\) nonzero at
all these points. The projections
\(\pi_i:T_i\to\mathbb P^p\) by \(s_0,\ldots,s_p\) are finite,
since \(L\) is ample and the sections have no common zero.
They are etale over a neighborhood of the origin in the
\(s_0\) chart.

Over a period jet suppose we have disjoint graphs on \(Z_n\)
as in [the point test](POINT_TRACES.md), reducing over the
central period to the intersections of all the \(T_i\) with
\(Z_n\). Give the graphs from each \(T_i\) a common nonzero
rational weight. Suppose their weighted K-class comes from
an ambient class of rank zero and trivial determinant.

For every sufficiently large \(n\) depending on the central list
but **independent of the period jet**, each \(T_i\) has a closed
flat lift inside the given ambient family over the jet, agreeing
on \(Z_n\) with precisely its assigned graphs. This also holds
over the complete base for a compatible family of weighted graphs.
For separate arbitrarily high orders, one gets formal lifts of
the same centers by the finite equations at the end of this proof.
In particular any nonzero primitive combination as in the ordinary
criterion then yields a bounded rank-five family after a fixed
multiplier on point jets.

## Degrees to choose once

We use \(L\) as the twist unit. Choose common positive integers
\(a,k,l\) as follows, increasing them in this order.

* Take degree \(a\) generators of each ideal \(I_{T_i}\) on \(Y\).
  Require \(H^0(Y,L^a)\to H^0(T_i,L^a)\) to be onto.
* Generate the relations among these generators by relations of
  total degree \(k\). Require also that every section of
  \(I_{T_i}(k)\) is a combination with coefficients of degree \(k-a\).
  Require that sections on \(Y\) of degrees \(a,k-a\) lift freely
  to the period jets.
* Write \(J_i\) for the image of \(\Omega_Y^p|_{T_i}\) in the
  canonical sheaf of the normal \(T_i\), given by restriction on
  its smooth locus. It equals that line on the smooth locus.
  Require \((\pi_{i*}J_i)(l)\) to be zero-regular, and
  \(H^0(Y,\Omega_Y^p(l))\to H^0(T_i,J_i(l))\) to be onto with
  the ambient sections liftable. Take \(l\ge p+1\) and require
  that sections of degree \(l-p-1\) on \(Y\) separate the finite
  points on \(S\), meaning their values can be prescribed.

All these requirements follow by Serre vanishing and generation.
The canonical sheaf used here is the reflexive extension from
the smooth locus. The image is coherent by restriction of the
ambient bundle to this coherent sheaf. A sufficient bound is
\[
               n\ \ge\ \max\{(4q-3)a+l,\ k+l\}-p+2.                  \tag{1}
\]

## A relative trace with ambient forms

For any liftable ambient \(p\)-form of twist \(b\), pull it back
to the graphs and divide by \(dx_1\wedge\cdots\wedge dx_p\) in the
\(s_0\) frame, with \(x_j=s_j/s_0\). Differentiate only in the
normal variables. The weighted sum is polynomial of degree at
most \(b-p-1\) modulo \(x_j^{n-1}\) over the period ring.

Indeed for \(\alpha_j\le n-2,\ |\alpha|\ge b-p\), use the box
of powers \(\alpha_j+2\). Multiply the form by
\(\prod_j s_j\) and \(s_0^{|\alpha|+p-b}\). This gives exactly
the total twist of those powers and kills the differential
relations of the box. Wedge with the relative \(d\log\) class as
in [the point proof](POINT_TRACES.md). The resulting trace is
zero by the ambient origin and the Koszul boundary. In graph
coordinates it is the coefficient of \(x^\alpha\) in the indicated
sum. One may work throughout with rectangular period jets, or
use relative Koszul duality over the period ring. For the latter
the trace is the iterated boundary followed by the smooth proper
trace. In local coordinates the graph equations and the powers
of the \(x_j\) form a complete intersection with free quotient
over the period ring. Its residue pairing is the top coefficient
pairing, so the coefficient statement holds in that ring.

## Correcting a generator

Induct across the period powers. Suppose all generators have lifts
vanishing on their assigned graphs modulo period degree \(m\),
beginning with \(m=1\). Work modulo degree \(m+1\). Choose arbitrary
extensions of the generators. The residual values on their own
graphs are in degree \(m\), so they are vectors of functions on
the central box. Work on one coefficient at a time.

For a chosen generator \(F\) of \(T_i\), write \(u\) for that
residual value on the sheets of \(T_i\). For each \(j\ne i\)
take a constant linear combination of the current generators for
\(T_j\) and let \(B\) be the product of those combinations. We
may choose them nonzero at every point of \(T_i\cap S\) by
disjointness and generation. Apply the relative trace above to
\[
                       F B^2\,\sigma,\qquad
                  \sigma\in H^0(\mathcal Y,\Omega^p(l))
\]
over the current period jet. On other sheets the square kills
the contribution since \(2m\ge m+1\). On the desired sheets
only the central values of \(B,\sigma\) are used at degree \(m\).
Thus on the box of power \(n-1\) the pairing against \(B_0^2 u\)
defines an output polynomial of degree at most
\((2q-1)a+l-p-1\). Divide by the common weight.

By the choice of \(l\) this gives a map on all sections of
\((\pi_{i*}J_i)(l)\). A zero section there pairs to zero on the
box, hence gives the zero polynomial by (1). The same holds for
linear relations with linear form coefficients by the one-degree
margin in (1). The evaluation kernel of a zero-regular sheaf is
one-regular, so these relations present the sheaf. As in
[the motion proof](VELOCITIES.md) we obtain a morphism
\[
        \pi_{i*}J_i \longrightarrow
                       \omega_{\mathbb P^p}((2q-1)a).
\]
Over the complement of the projected singular locus the finite
top-form trace pairing identifies this with a section of
\(L^{(2q-1)a}\) on \(T_i\). The omitted locus has codimension
at least two by normality and finiteness. The section extends
by normality. It agrees with \(B_0^2 u\) on the box of power
\(n-1\) since the tests generate and the sheets there are etale.

For any two choices \(B,B'\), cross multiply by the other
central square. The difference has degree \((4q-3)a\) and
vanishes on the box of power \(n-1\). Hence it is zero globally.
Indeed for any section of \(L^c\) on \(T_i\) vanishing on this
box, pair it against the same generating top forms. These traces
are global polynomials of degree at most \(c+l-p-1\), by finite
duality off codimension two and extension on projective space.
They vanish when \(c+l-p-1<n-1\), which suffices by the perfect
pairing on the etale locus. This applies also at \(c=k\).

Choose two such central products with no common divisor on \(T_i\).
This is possible because their systems have base locus of codimension
at least two there. Take one first and make the second nonzero at
the generic points of each divisor of the first. Both can still
be required nonzero at the finite testing points. Dividing by the
two squares gives a section of \(L^a\) outside codimension two
and hence on \(T_i\). It agrees with \(u\) on the box of power
\(n-1\). Subtract a lift of this section on \(Y\) in the current
period degree, using the choice of \(a\).

## Restoring the last layer every time

The remaining residual \(u'\) vanishes modulo \(x_j^{n-1}\).
Use the [ordinary trace](POINT_TRACES.md) with the corrected
\(F B^2\) times any lifted section of degree \(l-p-1\).
The chosen sections may be polynomials in the embedding coordinates,
taking \(l\) large enough to separate the points by such polynomials.
Equivalently take \(l\) large with higher vanishing to lift the
full linear system. The ordinary trace proof accepts arbitrary
ambient sections by using the section itself for its homogenization.

At degree \(m\) the trace is polynomial of degree at most
\((2q-1)a+l-p-1<n-1\) on the **full** box. Every remaining
coefficient has total normal degree at least \(n-1\), so the
polynomial is zero. The evaluation matrix of the separating
sections has a maximal minor invertible at the origin and hence
over the box. As \(B_0\) is a unit at each chosen point, \(u'=0\).
The corrections to different generators are independent in this
period degree. This completes their induction with no loss of
thickness.

## Flatness of the recovered component

Lift the chosen generating relations through the same period step.
The residual of a relation is a section of \(L^k\) on the center,
coefficient by coefficient. It vanishes on the assigned box by
the generator calculation. The trace injectivity above makes it
zero on \(T_i\). By the choice of \(k\), correct the coefficients
of the relation in the current period degree. This gives global
lifts of all the relations.

The equations now define a flat lift of \(T_i\). Locally take
the complex of lifted relations, lifted generators and the
structure sheaf, ending in the quotient. Exactness at the generator
term on the center gives the flatness criterion. Explicitly, any
relation modulo a smaller period power can be reduced to a sum of
lifted ones by subtracting in successive period degrees. Thus the
intersection of the generated ideal with the last period layer is
exactly the central ideal times that layer. This is the square-zero
flatness criterion, and induction proves the claim. Its intersection
with \(Z_n\) remains flat by the regular sequence on the central
\(T_i\). It contains the prescribed graphs and has the same
central fiber, so equality follows by flatness and Nakayama.

For compatible graphs use successive choices as above. For
unrelated solutions at arbitrarily high orders use the finite
spaces of generators and relations with their prescribed central
values, and apply the countable coefficient argument from
[the closed residue proof](CLOSED_RESIDUE.md). The resulting
lifted quotient on the projective family over \(A\) is flat by
the local criterion and properness. Its structure sheaf gives
an ordinary perfect class. This argument does not require a
uniform bound on the number of period coefficients that were
chosen independently before taking the simultaneous solution.

[Check 237](receipts/237_lift_equations.json) tests the margins,
the correction over ramification, the cross terms that would
remain with just one power of each other equation, and the last
layer of the box. It includes a failed lifted relation.
