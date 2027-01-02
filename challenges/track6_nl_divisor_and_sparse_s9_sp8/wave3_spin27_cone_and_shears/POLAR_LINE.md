# A uniform lower bound on the rank-two surface test

Use the [surface test](SURFACE_TUBE.md) for the **sixteenfold**.
Assume \(E_n\) is a rank-two bundle on \(N_n\) with first class zero
on the surface and second Atiyah value \(aZ\) there, \(a>0\) fixed.
Measure slopes by \(\theta|_S\), dividing degrees by \(\int_S\theta^2\).
Put
\[
                            M=\lfloor 2\sqrt a\rfloor+1 .
\]
Then for all sufficiently high orders
\[
                           \mu_{\max}(E_n|_S)\ \ge\ M.                 \tag{1}
\]
Moreover if these slopes are bounded above along an unbounded sequence,
at all sufficiently high orders in that sequence the central bundle
has a **nonzero map from \(\Theta^m\otimes P\)** for some integer
\(m\ge M\) and a flat line \(P\) from \(B\). The first class can for
instance be fixed by requiring trivial determinant.

This is stronger than failure of semistability, including at
\(4a\) an integer square. It does not assert that \(M\) is attainable.
The bound is independent of the chosen presentation, but stays constant
with the order. We prove it without extending any individual finite-order
bundle to an open set.

## Analytic families on an open set

Suppose the second assertion fails along a bounded sequence. Use
[the surface proof](SURFACE_TUBE.md) to obtain a formal bundle along
the surface and then an ordinary perfect complex which is a bundle
near it. The failure can be retained on the central surface. Indeed
only finitely many \(m\) need be excluded by the slope bound. For each,
the presence of the section is closed by upper semicontinuity and
properness of the variety of flat twists. Thus its complement can
be imposed on the central chart of the countable system. One can
retain the slope bound as well, or just the absence for **all**
\(m\ge M\) by including countably many open conditions, using finitely
many affine charts for each. The first class on \(B\) is zero by weak
Lefschetz to \(S\). The second character on \(B\) is \(aZ\) by the
first normal test.

Pass to an analytic open family with the same center as follows.
Take a coherent extension of the bundle on a neighborhood of \(S\)
in \(\mathcal B_A\), for instance the degree-zero cohomology sheaf of
the complex, and use a presentation
\[
        \bigoplus\Theta^{-e_i}\xrightarrow{\Delta}
                         (\Theta^{-k})^s\to F\to0
\]
with \(k\) large and all \(e_i>k\) large. Such a presentation follows
by successive generation. The minors of size \(s-1\) vanish identically
since the total space is integral and the cokernel has rank two on
an open set. These are finitely many equations in convergent local
coordinates for the sections. For positive powers the section spaces
are vector bundles over the period germ with base change by higher
vanishing. By [analytic approximation](https://arxiv.org/abs/1506.04717)
choose analytic entries solving the same equations, agreeing at the
center. The locus where rank is smaller than \(s-2\) misses \(S\) at
the center. Thus it has codimension at least three on the central
fiber and hence on every sufficiently nearby fiber by properness.
All references below to this family are on that smaller germ.

On each fiber \(B_z\), take the kernel \(R_z\) of the **dual** map
of bundles. It is reflexive by the depth condition on a second syzygy,
and agrees off the rank loss locus with the dual of the cokernel
bundle. Its first two characters are \(0,aZ\) in the marking. Indeed
the coherent cokernel on the smooth total analytic family is perfect,
so its derived restrictions have locally constant characters under
topological transport. They agree in codimensions one and two with
the actual open bundle since the complement on every fiber has higher
codimension. Dualizing changes only the sign of the first among these
two characters.

## From dense Gaussian isogenies to a general period

The rational real spin transports of the Gaussian period are dense in
a small period neighborhood. To see this take the fourteen real
generators
\[
      D_j=N_{g_j}+\overline{N_{g_j}},\qquad
      D'_j=i(N_{g_j}-\overline{N_{g_j}})
\]
on the space of one-forms. In the \(p,q\) convention conjugation puts
\(-g_j\) in the opposite block. Each real generator has square one
and is rational in real lattice coordinates. For \(D\) any of them use
\[
                    \frac{1+t^2}{1-t^2}I+\frac{2t}{1-t^2}D.
\]
This is a real exponential for \(|t|<1\), rational at rational \(t\).
Their product in fourteen parameters has surjective period differential
at zero. All preserve the marked polarization and \(Z\). At such a
rational point there is therefore a polarized isogeny up to scale
from the Gaussian torus by clearing denominators.

At each of these points \(R_z\) is unstable by [the rank-two exclusion](LOW_RANK_HULLS.md).
Indeed pullback to the Gaussian torus preserves reflexivity and
semistability if present. For the latter use uniqueness of the maximal
destabilizing subsheaf and descent by the finite etale deck group.
The pulled-back second character is a positive multiple of \(Z\).
The saturated positive subsheaf of the rank-two reflexive sheaf is
a line by depth.

There are only finitely many possible integral classes of these lines
on a small neighborhood. For a matrix \(T\) of such a first class in
a moving unitary frame, we have \(kI-T\succeq0\) by the inclusion
into the \(s\) copies of \(\Theta^k\). Indeed a nonzero component gives
an effective divisor class or the zero class, and translations give
the semidefinite sign. Since \(\operatorname{tr}T>0\), all eigenvalues
lie between \(-15k\) and \(k\). The frames and their inverses vary
in a bounded set locally, and the lattice is fixed. Every nonpolar
class of this finite list is Hodge only on a proper analytic set by
[the divisor calculation](SIXTH_DEGREE.md). The rational points off
the union remain dense. There the positive line has class \(m\theta\),
\(1\le m\le k\).

For each such \(m\), existence of a map from a flat twist of \(\Theta^m\)
to \(R_z\) is closed in the period neighborhood. Use the kernel of the
dual matrix on sections, or the cohomology in degree zero of its two-term
complex starting at zero with the varying flat twist. The latter is
upper semicontinuous by properness and perfection, and the family of
flat parameters is proper. This argument needs no flatness of the
kernels \(R_z\) as a family. The finite union of closed sets contains
a dense set and therefore contains every nearby point.

## The strict threshold

At a very general period take a positive line as above and saturate,
so its exponent \(m\) can only increase. It is still polar since the
Neron-Severi rank is one. The quotient is rank-one torsion-free with
first class \(-m\theta\). Comparing its double dual with it gives an
effective codimension-two cycle of class \(m^2\theta^2-aZ\). This
class is nonzero. By [the strict endpoint calculation](EFFECTIVE_ENDPOINT.md),
\(m^2>4a\). In particular \(m\ge M\).

Restrict the map to general complete intersection surfaces near \(S\)
in these nearby fibers, chosen to miss the rank loss locus. It remains
nonzero there. Specialize to the prescribed central \(S\), passing to a
fixed \(m\) and a limiting flat twist using properness. Upper
semicontinuity supplies the nonzero map on \(S\). There the kernel
bundle is the dual of the original central rank-two bundle. A rank-two
dual differs by tensoring with the inverse determinant, which is flat
on \(S\) and comes from \(B\) by weak Lefschetz. Thus the original
bundle also has the required map. This contradicts the retained absence.

Finally any failure of (1) at unbounded orders would itself give an
upper bound \(M\) along that sequence and preclude every indicated
line. This proves (1).

[Check 211](receipts/211_polar_line.json) tests the real involutions,
rational boosts, the degree interval and the integer endpoint including
a perfect square.
