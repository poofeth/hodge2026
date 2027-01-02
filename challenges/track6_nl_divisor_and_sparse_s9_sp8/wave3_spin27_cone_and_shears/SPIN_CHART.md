# Algebraic coordinates for the seven periods

The seven-variable formal base used here is the completion of
a smooth seven-dimensional algebraic parameter space of polarized
sixteenfolds at a marked point. The seven formal coordinates need
not themselves be algebraic functions. In particular we can use
an algebraic system of local parameters for the full jet
\(\mathfrak m^h\) without changing that jet. This assertion is
about the abelian schemes. The particular family of fourfold cuts
can be included by allowing their coefficients to be extra
parameters.

Work on the Siegel moduli space with a full level structure of
level at least three. Take the integral multiple of the marked
rational class \(Z\) needed for the lattice in degree four.
Use the polarized variation with the weight-two Tate twist,
now of weight zero. By
[Cattani, Deligne and Kaplan, Theorem 1.1](https://arxiv.org/pdf/alg-geom/9402009#page=3)
the space of integral Hodge classes of bounded polarization norm
is algebraic, finite over the moduli space. Take the point with
this specific class and the bound large enough to include it.
Locally in the flat marking this is the corresponding single
Hodge germ. Other integral classes in the finite space can be
kept separate.

In the \(p,q\) coordinates of [the trace calculation](TRACE_BOUND.md)
take the full polarized graph \(p\mapsto p+M(p)\). The condition
on \(M\) is \(N_M L=0\), a space of dimension 136. Indeed the
scalar polarization is a multiple of \(L\), and the graph changes
its filtration by \(\exp N_M\). For the real class \(Z\) the
Hodge condition is equivalent to membership in \(F^2\).
Transform the filtration back by \(\exp(-N_M)\). Its component
with one holomorphic index is exactly \(-N_M Z\). If this
vanishes, the term with no holomorphic index also vanishes.
Thus the entire germ is the linear subspace
\[
                        N_M L=0,\qquad N_M Z=0 .
\]

[Check 242](receipts/242_spin_chart.json) computes its dimension
in the full chart. Use the 256 signed tensor words in the four
letters \(I,X,J,H\). They form a basis of all matrices, and
136 words satisfy the first equation. The columns obtained by
applying the second equation to those words have rank at least
129 already modulo 101. The seven named columns \(g_j\) all
vanish integrally. Hence the germ is exactly the smooth
seven-plane. The identity word satisfies the second equation
but fails the first, so omitting the polarization would change
the count.

Use a smooth affine neighborhood of this point in the algebraic
space of classes, shrinking and taking an etale chart as needed.
A symmetric polar line can also be chosen locally after finite
etale base change. The formal graph and the completion of this
chart are identified by the analytic coordinates above, including
the marked universal family. The identity of the power jets is
invariant under the invertible change of formal parameters.
