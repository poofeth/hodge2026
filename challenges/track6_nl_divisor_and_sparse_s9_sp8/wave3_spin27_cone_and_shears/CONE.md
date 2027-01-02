# Isolated singularities require rank at least fourteen

Let \(R\) be a stable reflexive sheaf on the marked Gaussian product
with
\[
              c_1=0,\qquad \operatorname{ch}_2=aZ,\qquad a>0 .
\]
**If the rank is at most thirteen, \(R\) is a bundle.** In particular
the [rank-four exclusion](RANK_FIVE_TEST.md) and the full rank-five
interval hold for stable reflexive sheaves as well. There is no
assumption about the higher characters.

This is a local regularity result for a sheaf which admits the full
set of connections in [the varying metric proof](CENTRAL_ENERGY.md).
Stability on the product supplies those connections. They need not
be the same connection. The [local rank-fourteen example](LOCAL_CONE.md)
shows that the cutoff in the local result is sharp. The example does
not construct a global sheaf on the product.

## The common cone

In the stable case the varying metric proof works with all seven
parameters regardless of rank. The singularities are isolated by
[the Clifford argument](LOW_RANK_HULLS.md). Suppose one occurs at the
origin. Work on a small punctured ball in the fixed holomorphic tangent
space \(V=\mathbb C^8\otimes\mathbb C^2\), using the original marking.
For small \(v\in\mathbb R^7\) we have an admissible connection of
invariant curvature for
\[
       H_v=I+i g(v),\qquad J_v z= H_v\epsilon\bar z/\sqrt{1-|v|^2}.
\]
At this point \(I\) in the matrix formula is the identity. Write
\(I_c\) for the fixed complex structure on tangent vectors.

Use [Chen and Sun, Theorem 1.1 and Section 2.1](https://arxiv.org/pdf/1912.09561#page=4).
For each metric the limiting connection under rescaling is a cone,
its underlying reflexive sheaf on \(V\) is the same algebraic
tangent sheaf, and the codimension-two cycle of concentration is
the same algebraic cycle. These last two data depend on the
holomorphic stalk. To use their Euclidean coordinates for different
flat metrics, choose linear holomorphic isometries and transport
back. Optimal extensions, slopes on the exceptional projective
space with \(\mathcal O(1)\), reflexive hulls and cycles all commute
with these linear identifications. Thus it is the **same** pair in
the original coordinates.

Off the origin the bad set is the support of this cycle together
with the singular set of the limiting reflexive sheaf. Indeed the
rescaling sequence converges smoothly off the concentration set,
and its part outside the singularities of the limit has pure complex
codimension two. This is the description on
[pages 6 and 7 of Chen and Sun](https://arxiv.org/pdf/1912.09561#page=6).
For a fixed metric the bad set is complex analytic also for \(J_v\).
To see this, on the punctured ball the rescaled connections are
Hermitian Yang-Mills in the induced complex structure, since their
curvature is quaternionically invariant. Use the same subsequence
and the same set defined by concentration of curvature energy. The
analyticity assertion used in that description applies locally on
every ball avoiding the origin. It needs no extension of the
original sheaf in the other complex structure at the origin.

This common conical set must be empty off the origin. Otherwise use
a regular point on a positive-dimensional component, regular also
for \(J_0\) and seven small coordinate choices of \(J_v\). One can
do this on the locus of largest real dimension by removing finitely
many lower dimensional sets. The real tangent there is invariant
under \(I_c,J_0\) and all seven \(J_v\), hence under
\(J_v J_0^{-1}=H_v/\sqrt{1-|v|^2}\). The first six spatial Clifford
matrices generate the full eight by eight matrix algebra over
\(\mathbb C\), by their 64 independent products. Any such tangent
must therefore be \(\mathbb C^8\otimes W\). The color subspace \(W\)
cannot be a complex line since its antilinear operator squares to
\(-1\). Neither zero nor the whole space is possible at this point.
This proves smooth convergence away from zero, with no residual
cycle.

## A single holomorphic bundle on projective space

The limiting curvature annihilates the radial vector by the cone
equation, and is still quaternionically invariant by smooth
convergence. Hence it annihilates all tangent vectors along every
punctured quaternionic line. The connection descends to quaternionic
projective space for this metric. In detail, along each fiber the
connection is flat and the fiber is simply connected. Trivialize by
parallel transport there. The mixed curvature equation makes all
horizontal connection coefficients independent of the fiber point
in a local product chart. Pull back this descended connection to
\(\mathbb P(V)=\mathbb P^{15}\) to obtain a Hermitian bundle \(F_v\).
Its pullback on \(V\setminus0\) is the cone with its connection.
The complex projective map is holomorphic. The curvature downstairs
is of type \((1,1)\) and primitive for the Fubini-Study metric of
\(H_v\), since upstairs it annihilates the complex radial direction
and has zero mean curvature. Thus \(F_v\) is polystable of slope zero.
For example, the usual second fundamental form inequality gives
semistability, with equality only for parallel summands.

The \(F_v\) are isomorphic as holomorphic bundles. Their pullbacks
to the punctured tautological line are isomorphic by Chen and Sun.
Expand an isomorphism along the line by Laurent series. The term of
weight \(d\) is in \(\operatorname{Hom}(F_v,F_w(d))\), so all negative
weights vanish by slope. The same holds for the inverse. Taking the
constant terms gives inverse maps on projective space. Write \(F\)
for this common holomorphic bundle.

Let \(\sigma_v\) be the antiholomorphic projective map induced by
\(J_v\). It preserves the projection to the quaternionic line
space. Consequently
\[
                 \sigma_v^*(\overline F^{\,\vee})\simeq F
\]
holomorphically. Indeed the Hermitian metric identifies the bundle
smoothly with its conjugate dual by a connection-preserving map.
The connection was pulled back from the quaternionic line space,
so transport under \(\sigma_v\) preserves it, and taking the
\((0,1)\) parts after conjugation gives the stated isomorphism.
Composing with the corresponding assertion for \(J_0\) shows
that \(H_v\) preserves the holomorphic isomorphism class projectively.

## Spatial symmetry on a stable summand

The stabilizer of the isomorphism class in the linear group is
algebraic and closed. For polystable bundles of the same slope the
dimension of \(\operatorname{Hom}(F,g^*F)\) is the dot product of the
two multiplicity lists on stable types. The lists have equal
Euclidean length, so equality with \(\dim\operatorname{End} F\)
characterizes isomorphism. Apply upper semicontinuity. Differentiating
the normalized \(H_v\) gives \(i g_j\). The spatial matrices \(g_j\)
and \(g_jg_k,\ j<k\), are 28 independent skew matrices, hence the
complex Lie algebra contains the full \(\mathfrak{so}_8\) on the
spatial factor. Thus \(SO(8,\mathbb C)\) preserves \(F\).

It preserves each stable isomorphism type separately. For each type
the sets sending it to the finitely many types in \(F\) are closed
by the same Hom test, and the group is connected. Fix one stable
summand \(U\). Its determinant is trivial. For the compact
\(SO(8)\) choose determinant-preserving lifts to \(U\). Together
these form a covering group with finite kernel, since the
isomorphisms before fixing determinant form the nonzero part of a
line bundle by simplicity and cohomology and base change. Thus the
simply connected \(\operatorname{Spin}(8)\) acts on \(U\).

Consider
\[
       Q^6\times\mathbb P^1\ \subset\ \mathbb P(V),\qquad
       ([z],[w])\longmapsto[z\otimes w],\quad z^t z=0 .
\]
The hyperplane class restricts to \(x+y\), the respective hyperplane
classes. The compact group acts transitively on the quadric of
oriented real two-planes, with stabilizer
\((\operatorname{Spin}(2)\times\operatorname{Spin}(6))/\{\pm(1,1)\}\).
Over the color line the restriction therefore splits smoothly into
homogeneous bundles on \(Q^6\) tensored with multiplicity bundles
on \(\mathbb P^1\). This follows by taking the isotypical projections
of the compact stabilizer along the color line and inducing back.
In particular arbitrary degrees of multiplicity bundles have to be
allowed.

The representation of \(\operatorname{Spin}(6)\) there can be read
at a real spatial line, where the stabilizer contains
\(\operatorname{Spin}(7)\). In fact the path
\([e_1+i t e_2]\), \(0\le t\le1\), has the same subgroup fixing
the first two axes. Its multiplicities are continuous integers by
character integration. At ranks below fourteen the only irreducible
\(\operatorname{Spin}(7)\) representations available are the trivial,
the vector of dimension seven and the spin of dimension eight.
This follows from the Weyl dimension formula in
[check 226](receipts/226_cone.json). The vector restricts to a six
and a trivial representation, and the spin to the two half-spins
of dimension four, by their weights.

## The two Chern coefficients

The central element \(-1\) of the spin cover acts on \(U\) by a
scalar. The possibilities on the real line are therefore just
trivial copies, one vector and trivial copies, or a single spin.
We exclude negative \(\operatorname{ch}_2(U)\) in every case.
Write it as \(c\) times the square of the hyperplane class.
On the product above the coefficients of \(x^2,xy\) must be
\(c,2c\), respectively.

The orthogonal complement of the tautological oriented real plane
has complexification of character \(8-e^x-e^{-x}\). Its three
pairs of formal weights \(\pm u_j\) thus satisfy
\(\sum u_j^2=-x^2\). A half-spin has the four weights
\((\pm u_1\pm u_2\pm u_3)/2\) with fixed sign parity. Their sum
vanishes and the second character is \(-x^2/2\). To descend through
the stabilizer quotient its circle weight \(d\), in units of the
oriented plane, must be half-integral with odd numerator. After
including that weight, the coefficient on \(x^2\) becomes
\(2d^2-1/2\ge0\). These computations use the rational splitting
principle for the weights of the stabilizer. No half-integral
line bundle on the quadric is needed.

In the vector case the six has integral circle weight \(d\), and
the trivial pieces have integral weights \(t_j\), counted with
multiplicities. The two tests from first degree and the putative
negative second degree are
\[
           6d+\sum_j t_j=0,\qquad
           2c=-2+6d^2+\sum_j t_j^2<0 .
\]
They force \(d=t_j=0\), and \(c=-1\). But now the mixed coefficient
on \(xy\) is zero regardless of the multiplicity degrees. Each
homogeneous factor has zero first character on the quadric.
This contradicts \(2c=-2\). For trivial copies alone,
\(2c=\sum t_j^2\ge0\) directly.

Consequently \(c\ge0\). A stable summand with its zero-mean-curvature
connection also has \(c\le0\), with equality only for a flat
connection by the Chern-Weil norm identity. Thus the cone is flat.
The mixed coefficient test is essential. At rank fourteen two
vectors already allow two sixes of weight zero and two lines of
bidegrees \((1,-1),(-1,1)\), giving exactly \(-x^2-2xy\).

## Removing the point

A flat cone with no concentration off the vertex forces vanishing
scaled energy. Indeed the rescaled energies on the annulus between
radii one half and one tend to zero. By stationary monotonicity
the scaled energies on the ball have a limit \(D\), so the annular
limit is \((1-2^{-28})D\) in real dimension 32. Thus \(D=0\).
Stationarity for the original admissible connection is the property
used in [Chen and Sun, Section 2.1](https://arxiv.org/pdf/1912.09561#page=5).
Apply [Tao and Tian, Theorem 1.1](https://arxiv.org/pdf/math/0209352#page=2)
on a sufficiently small rescaled cube. If a trivialization on the
punctured cube is needed, smooth convergence to a flat connection on
one annulus gives one on its sphere, which extends by radial transport.
The resulting smooth extension is integrable since its \((0,2)\)
curvature vanishes off the point. Its holomorphic bundle agrees with
the original reflexive sheaf by extension across codimension two.
This contradicts singularity and proves the result.
