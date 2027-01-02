# No semistable reflexive representative of rank two or three on the product

Let \(B=E_i^{16}\) with the marked product polarization. There is no
slope-semistable reflexive sheaf \(R\) on \(B\) with
\[
               1\le r\le3,\qquad c_1(R)=0,\qquad
                       \operatorname{ch}_2(R)=a Z,\quad a>0.           \tag{1}
\]
There are **no** assumptions on the other characters or on lifting the
sheaf. In particular any central rank-two presentation on a neighborhood
of [the test surface in the product](RANK_TWO_TUBE.md) of the indicated
character has a positive line in its reflexive extension. A bundle on
such an open set has a unique reflexive extension by extending coherently
and taking its double dual. The complement has codimension at least three,
so (1) is unchanged. The positive line restricts to a nonzero map on the
test surface when it meets the generic rank-one locus. For a saturated
line this need not hold for an arbitrarily special surface contained
in the zero set, so below we explain the slope statement separately.

The proof of the stable rank-three case uses [one restricted triple
calculation](MISSING_PAIR.md). We first give the rank-two argument,
including the rank-two factor that could occur in a strictly semistable
rank-three sheaf.

## Using translations normal to a subtorus

By [the varying metric argument](CENTRAL_ENERGY.md), the stable hulls
in a semistable filtration carry hyperholomorphic connections for the
original flat quaternionic structure, and their singular sets have
codimension at least eight since \(k\ge8-r\ge5\). There are no
codimension-two defects. In the stable case \(k=7\) and the singularities
are at most isolated. Indeed the normal space at a smooth point of any
component is invariant under all seven \(g_j\) and the antilinear \(J_0\).
The spatial matrices generate the full eight by eight matrix algebra
already with six generators, by the 64 Clifford products. An invariant
complex space is thus the spatial space tensored with a color subspace.
The latter cannot be a line since the real structure on the color has
square \(-1\).

Let \(G\) be a stable hull of rank two, with \(c_1(G)=-x\). Twist by a line of first class \(x/2\) after a common multiplication
cover. We use a connection of constant invariant curvature on this
line, available by [the metric comparison](CENTRAL_ENERGY.md), and the
induced pullback metric, keeping the original marking.
Write \(U\) for the corrected second character. On the smooth locus
we use the normalized Atiyah forms \(z_i\) for every constant translation
vector, including normal ones. The fourth character there is \(U^2/12\)
by rank two and zero first character.

We use the following facts about restriction. On deleting a set of
codimension \(c\) in the smooth product, cohomology of each bundle
of differential forms in degrees \(j\le c-2\) is unchanged by the
local cohomology depth bound. Thus all scalar Atiyah traces through
length four on the smooth locus are the restrictions of their usual
cohomology classes on \(B\), with the input indices in the full
translation space. The normalized fourth character identity therefore
holds on \(B\) through this degree. Products anticommute in cohomology
by the same covariant derivative homotopy as in [the trace proof](TRACE_BOUND.md).
For any rational quaternionic subspace giving a translated subtorus
disjoint from the singular set, pull back these forms on their **output**
indices. In particular the scalar traces are computed by restricting
the output of the constant cohomology tensors. The input translations
can still be arbitrary. The operation \(\natural\) on the restricted
forms takes a translation to its quaternionic partner, up to the common
curvature sign, by the pointwise invariant curvature identity. It
commutes with harmonic projection on the subtorus, by the Laplacian
calculation in the same proof. This verifies the trace and pairing
rules even for normal translations.

## A two-plane restriction

First suppose \(U=aZ\). Take the plane with paired complex indices
\(0,1,8,9\), and a translate avoiding singularities. The normalized matrix
\(T(U)/a\) compressed to this space, in lexicographic pair order, is
\[
       \begin{pmatrix}
       6&0&0&0&0&6\\0&4&0&0&0&0\\0&0&2&2&0&0\\
       0&0&2&2&0&0\\0&0&0&0&4&0\\6&0&0&0&0&6
       \end{pmatrix}.                                                \tag{2}
\]
It has rank four. A parallel splitting of the corrected bundle on
this plane would give opposite line classes and hence the square
of one Hermitian form. Its matrix would have rank \(\binom j2\) for
some \(0\le j\le4\), impossible. The restriction is polystable by its
hyperholomorphic connection. Thus it has only scalar holomorphic
endomorphisms, by the mean-curvature identity.

Use the translation bivector
\[
                     u=e_1e_9-e_3e_{11}-e_7e_{15}.
\]
For the two alternating pairings \(R(u,u^\natural),W(u,u^\natural)\)
computed from the trace of \(Z\) as in [the fourth-character test](FOURTH.md),
the values are \(-144,-384\). They use six of the eight quaternionic
coordinates, omitting the pair of spatial positions 2 and 6.
The class \(z_u-\operatorname{tr}(z_u)/2\) on the subtorus is primitive,
since contraction is a trace-free harmonic degree-zero endomorphism.
Consequently
\[
                  0\le R(u,u^\natural)-\tfrac13 W(u,u^\natural)
                                =-16 .                                \tag{3}
\]
Here \(1/3\) is \(h=2/6\) from \(U^2/12\). This contradiction proves the
stable rank-two assertion. It also works on the product of the first
seven quaternionic coordinates with \(U=aZ\) restricted there. In that
case omit the last term \(e_7e_{15}\) of the original four-term test
and keep \(-e_5e_{13}\) instead. Both three-term tests have the same
strict margin.

## All strictly semistable cases in ranks at most three

If every stable hull is a line, the [mixed matrix rank 16](CENTRAL_ENERGY.md)
excludes their sum. The only remaining case is a rank-two stable hull
\(G\) and one line of first class \(x\). If \(x=0\) use (3). Otherwise
the corrected second character is
\[
                             U=aZ-3x^2/4 .
\]
The space of allowed variations \(v\) from [the metric proof](CENTRAL_ENERGY.md)
has dimension at least six. Rotate directions so the first six are
active. The Hermitian matrix of \(x\) anticommutes with these six
generators. It is therefore \(i g_6\) times a Hermitian color matrix,
since multiplication by \(g_6^{-1}\) reduces the calculation to their
commutant. The quaternionic line condition forces this color matrix
to be real scalar. In fact \(C J=J\overline C\) for a Hermitian
two by two \(C\) implies this immediately.

On the plane of (2), the correction from \(x\) is zero. Moreover the
restriction to the plane of its contraction with every input translation
in \(u\) and \(u^\natural\) is zero. Indeed \(g_6=ZJZ\otimes I_2\)
carries the plane to precisely the omitted spatial positions 2 and 6.
Thus both \(R,W\) in (3), including the crossed terms in \(W\), have
the same values with \(U/a\) in place of \(Z\).

After the real rotation the specified plane could be irrational.
Approximate it by rational quaternionic planes and take avoiding
translates. The rank test excluding a parallel splitting persists near
(2). More explicitly the set of squares of quaternionically invariant
Hermitian line forms is closed. The paired eigenvalues are
\(s,-s,t,-t\), so the matrix of the square bounds both \(s^2,t^2\).
A convergent sequence of such squares therefore has a subsequence
of convergent underlying forms. This proves closedness. The two
trace pairings of the corrected \(U/a\) vary continuously too, so (3)
is still strictly violated nearby. This finishes all the ranks in (1)
except stable rank three, treated in [the companion proof](MISSING_PAIR.md).

## What follows on the surface

For rank two, saturation and reflexivity give a destabilizing line
\(P\) of positive degree on \(B\). In particular even if its map vanishes
on \(S\), take a general nearby complete intersection of the same type
avoiding the deleted set. There the line injects and has the same
normalized degree. The maximal slope on \(S\) is at least this value
by openness of the slope bound, or by the relative Quot scheme for
the restricted line quotient on general surfaces and specialization
to \(S\). The latter argument uses the fixed Hilbert polynomial on a
dense open and properness of Quot. Thus semistability **on the test
surface** is impossible for these central open presentations on the
product. A positive bounded slope remains possible. A statement about
a bundle on one finite thickening alone would require an extension to
an open set.

[Check 208](receipts/208_low_rank_hulls.json) verifies (2), both three-term
values in (3), the effect of the line correction, the Clifford span
and the test with one translation pair missing.
