# Why the special pencil still fails

The [two-equation estimate](TWO_EQUATIONS.md) fails for a transverse
list of arbitrarily many fibers in the example at the end of that
proof. Even this example cannot correct the nonpolar intersections at
arbitrarily large normal thickness. In fact **one fixed pencil of
this type permits only bounded thickness, independently of how many
fibers are used**. This conclusion concerns the entire central
thickening as before. The actual first-order motions on distinct
graphs need not come from motions in the pencil.

Fix that pencil, and take the initial complete intersections of
[the point construction](POINT_COST.md) general independently of
it. The claimed bound may depend on the pencil, the initial pairs,
and the embedding. Require the usual transverse distinct intersections
with the testing surface. A finite list of such fixed pencils also
works if their swept divisors are distinct. We give the proof for one.

## A variant of the velocity lemma

Fix one component \(T\) which fails to move in a chosen first-order
direction. Let \(M=\bigwedge^{p+1}\mathcal V\) as in
[the velocity lemma](VELOCITIES.md). A fixed coherent subsheaf
\(K\subset M\) suffices for that proof if

* its tests vanish on the other components in the respective exterior
  quotients, and
* its image \(J\) in \(G_T=\omega_T\otimes N_T^\vee\) agrees with
  \(G_T\) off codimension at least two in \(T\).

Here \(K\) must be independent of the number of added components.
Choose \(l\) large enough for the sections of \(K(l)\) to map onto
those of \(J(l)\), and for \(\pi_*J(l)\) to be zero-regular. These are
Serre vanishing on the kernel and regularity on projective space.
Take \(l\ge p+1\) and use (1) of the velocity lemma.

Indeed that proof uses just the polynomial traces and the linear
relations among generators. It gives a sheaf map
\(\pi_*J\to\omega_{\mathbb P^p}\) even if \(J\) is not locally free.
It extends uniquely to \(\pi_*G_T\), since the two sheaves agree off
codimension at least two under the finite projection, and the Hom
from the latter bundle to the canonical line is locally free.
The maps agree on the subsheaf by torsion-freeness of the target.
The resulting section of \(N_T\) projects to the required constant
if even one sheet of the testing fiber is in the locus of equality
and \(T\) is connected. In the application all sheets can be taken
there. As before divide by the fixed nonzero weight. This would
lift \(T\), a contradiction.

## The tests vanishing on every fiber

Write \(f:\Gamma\to D\subset Y\) for the finite projection in the
pencil example, and \(u:\Gamma\to\mathbb P^1\) for the pencil.
The first map is birational onto its image. In fact the incidence
of two distinct parameter values over the same point has dimension
at most \(d-2\). With two parameter values and a point of \(Y\)
we have four independent linear conditions on the two general
sections. The dimension bound follows on a general choice by the
fiber dimension theorem. The image \(D\) has dimension \(d-1\).
Hence on a dense open of \(D\) the map is an isomorphism and \(u\)
is smooth. Each point there lies on a single smooth fiber, with its
tangent plane varying algebraically.

Use the open of \(\Gamma\) over the smooth parameters of the pencil.
There \(f^*\mathcal V\to\Omega^1_{\Gamma/\mathbb P^1}\) is surjective
since the fibers embed into \(Y\). The exterior quotient with one
conormal factor makes sense on this whole open. Take \(K\) to be
the kernel of the evaluation of \(M\) there, imposing also vanishing
in the exterior quotients of the other fixed components.
This is coherent. It is a quasi-coherent subsheaf of \(M\) on a
noetherian variety, by quasi-compactness of the open and the finite
projection. It gives vanishing on **every** chosen smooth fiber.

Off \(D\) and the other fixed components, \(K=M\). At a general point
of \(T\cap D\) the two relevant tangent planes, of \(T\) and of the
unique pencil fiber, are transverse in \(Y\). To check this, the
bad locus where the swept divisor is not covered as above has
codimension at least two in \(Y\). Its intersection with the
independent general \(T\) has codimension at least two in \(T\).
On the smooth open each of the two very ample sections cutting \(T\)
has arbitrary value and first differential at a given point. In
addition to their two vanishing conditions, dependence of their
restrictions to the \(p\)-dimensional fiber tangent space has
codimension \(p-1\). Varying the point over \(D\) of dimension
\(p+1\) gives at most a finite bad set for general sections.
Here \(p\ge2\).

At the remaining points of \(T\cap D\) take two local independent
conormals of the pencil fiber along the open of \(D\), lifting them
to local sections of \(\mathcal V\) on \(Y\). Their wedge with any
further \(p-1\) one-forms is in \(K\) locally, away from the other
fixed components. Indeed it has two conormal factors along every
fiber in the open. On \(T\) those first two slots give independent
tangential one-forms by transversality. Completing to \(p\) and
adding an arbitrary conormal factor generates \(G_T\) there.
Thus \(J=G_T\) off codimension two. The finitely many points
\(S\cap T\) can be chosen away from \(D\) and the other fixed
components by generality. The variant of the lemma gives the
asserted bound.

For finitely many distinct swept divisors take the intersection of
the kernels. Pairwise intersections of the divisors meet \(T\)
in codimension at least two, so the same proof applies. It does not
give a bound independent of the degrees or number of swept divisors.

[Check 221](receipts/221_pencil_velocities.json) tests the incidence
dimensions and the exterior quotient at a crossing, including the
failure when the two tangent planes share a hyperplane.
