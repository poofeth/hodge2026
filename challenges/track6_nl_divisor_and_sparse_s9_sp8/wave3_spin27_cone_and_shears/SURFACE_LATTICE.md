# The minimum self-intersection for a horizontal surface class

Use the marked product \(B=E_i^{16}\) and take a very general smooth complete intersection \(X\) of twelve members of \(|t\Theta|\), \(t\ge6\). Here \(\Theta\) is the product of degree-one lines and \(\theta=c_1(\Theta)\). Let \(S\) be a nonempty smooth connected surface in \(X\). If \([S]\) stays of Hodge type to first order in all seven spin directions, then
\[
                  \boxed{\quad\frac{[S]^2}{\int_S\theta^2}
                                         \ge\frac5{13} .\quad}        \tag{1}
\]
The numerator denotes self-intersection in \(X\). On the other hand [the normal bundle calculation](MOVING_CUTS.md) gives at most \(297/800<5/13\) if the normal determinant has degree zero. Such surfaces therefore do not occur with all seven directions and that degree. The qualifier on the cuts is important.

## Why the integral surface class comes from the product

For a very general choice, every algebraic surface on \(X\) has rational class from \(B\). Here are details to specify the use of generality. Fix eleven general cuts, making a smooth fivefold \(M\), and vary the last one as a hyperplane of the embedding by the sections from \(B\). On the smooth hyperplane sections, the cohomology in degree four splits into the image from \(M\) and its orthogonal complement. The image comes from \(B\) by weak Lefschetz and is nondegenerate by hard Lefschetz. The complement is the vanishing cohomology and has irreducible monodromy by [Picard-Lefschetz theory](https://arxiv.org/pdf/1807.02646#page=3), also [Deligne, Corollary 5.5](https://www.jmilne.org/math/Documents/DeligneWeilI.pdf#page=17). In the latter formulation the span of the vanishing cycles is taken modulo its radical. Here the pairing is nondegenerate on that span. Concretely the cycles span the complement, are conjugate up to sign, and a subspace invariant under all reflections must contain a vanishing cycle unless it is orthogonal to all of them.

The complement has a nonzero \((4,0)\) part. Indeed \(K_X=\Theta^{12t}|_X\), and \(h^0(X,\Theta^t|_X)\ge t^{16}-12>\binom{16}{4}\). The restriction estimate follows from the Koszul sequence. Apart from the twelve constant multiples of the defining equations, the terms for relations in degree zero use negative powers on \(B\), with cohomology only in degree sixteen. Multiplication by a nonzero section of \(\Theta^{11t}|_X\) embeds these sections in the canonical sections.

To apply this to all surface classes, consider the countably many relative Hilbert schemes of the smooth sections of the twelve-cut family. Stratify their smooth-surface loci so that the maps to the base are smooth near points of the strata dominating the base. This follows by generic smoothness and induction on the remaining closed subsets, using the reduced structures. Exclude the closures of the images of the strata not dominating the base. Any surface still under consideration then lies in a local family over an open neighborhood of its base point. Its class continues flatly as a Hodge class there. In particular this holds on an open set of the last hyperplane system with the first eleven fixed. Continue the class on the universal cover of the smooth system. The Hodge condition persists by holomorphicity of the filtration and analytic continuation, so the span of the monodromy orbit of its vanishing part would be entirely of type \((2,2)\). Irreducibility and the \((4,0)\) part rule this out.

The restriction on integral degree-four cohomology has saturated image. For the last cut the integral homology map \(H_4(X)\to H_4(M)\) is onto by the [Lefschetz hyperplane theorem](https://people.math.harvard.edu/~mpopa/571/chapter1.pdf#page=1). The earlier maps to \(B\) are isomorphisms in that degree. Hence every integral four-cycle on \(B\) is available for testing the periods of an ambient class by restriction to \(X\). A rational preimage of \([S]\) therefore has integral periods. This suffices here since the cohomology of the torus is torsion-free.

The ambient class is of type \((2,2)\) and is killed by the same seven lowerings as \([S]\), by naturality of restriction and injectivity in degree four. Thus by [the spin invariant calculation](TRACE_BOUND.md) it has form \(a\theta^2+bZ\). Here \(b\) is a coefficient of the surface class and can have either sign. It need not be the multiplier of a proposed bundle.

## The lattice and its minimum

Use integral one-forms \(dx_i,dy_i\) on the sixteen factors, numbered from zero. For a real skew matrix \(g\) write \(g(x)=\sum_{i<j}g_{ij}dx_i\wedge dx_j\), and likewise for \(y\). With the matrices of [the trace calculation](verify_01_trace.py) put
\[
  A=\epsilon(x)-\epsilon(y),\qquad
  C=\sum_{i,j}\epsilon_{ij}dx_i\wedge dy_j,\qquad
  R_j=g_j(x)+g_j(y).
\]
Expanding \(p=(dx+i\,dy)/\sqrt2,\ q=\epsilon\bar p\) gives
\[
      \theta=\sum_i dx_i\wedge dy_i,\qquad
                 Z=-\theta^2-A^2-C^2+\sum_j R_j^2 .
\]
The square of every integral two-form is even on the torus. Among the simultaneous coefficients of \((\theta^2,Z)\) in the exterior basis are \((0,2)\) and \((-2,2)\). [Check 137](receipts/137_surface_lattice.json) computes all nine nonzero coefficient pairs and the gcd four of their two by two minors. Thus the exact integral condition is
\[
                          a,b\in\tfrac12\mathbb Z .
\]

Divide all intersection numbers on \(X\) by \(t^{12}16!\). The normalized degree \(d\) of \(S\) and the ratio in (1) are, by [the primitive intersection numbers](DEGREE.md),
\[
      d=a-\tfrac85 b>0,\qquad
      R=d+\frac{48}{325}\frac{b^2}{d}.
\]
If \(R\le5/13\), then \(d\le5/13\), and the arithmetic and geometric mean inequality gives \(|b|<1\). Only \((a,b)=(-1/2,-1/2),(1,1/2)\) remain. Their ratios are \(11/26,5/13\) respectively. This proves the bound, with sharpness here referring to the integral lattice and positive degree alone.

One more consequence used in the moving-cut estimate is
\[
          \int_S \theta D_j=\frac1{16}\int_S\theta^2
                            \quad (0\le j<16),                       \tag{2}
\]
where \(D_j\) is a coordinate fiber divisor. Indeed \(\theta[S]=d\theta^3\) in \(H^6(X)\) by the primitive decomposition of \(Z\). The product polarization gives (2) after pairing with \(D_j\).
