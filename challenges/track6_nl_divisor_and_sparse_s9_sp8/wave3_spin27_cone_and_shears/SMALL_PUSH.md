# Arbitrarily small slopes give exact signed classes but fail the monad test

Take the abelian scheme over a joined base \(S_h\), the class \(y_h\) of [the tower](TOWER.md), and the fixed fourfold of [the rank-five calculation](INTERLEAVE.md). Use slope one for \(\theta\). There is an integral identity for **every** positive integer \(N\):
\[
              y_h=\sum_{j=1}^{33}(-1)^{j+1}\binom{33}{j}
                               [1+jN]_* y_h .                         \tag{1}
\]
Here brackets in front of a push denote the multiplication isogeny. If \(y_h=[D]-17\) as above, this is a signed sum of bundles, using only pushes of \(D\) and \(\mathcal O\). At any given \(h\) their central restrictions, and those of their duals, have arbitrarily small upper slope on **every** curve relative to the degree of \(\theta\) by choosing \(N\) large enough. Pull (1) back to the fourfold and add five trivial lines. This gives the exact desired signed class with no loss from the nilpotents or torsion.

There is a restriction on using these terms. Given any finite list of central bundles \(D_i\) on \(B\), choose sufficiently large positive integers \(n_i\) as below. Use on \(X\) terms built by sums, flat twists, duals, direct summands and successive extensions from
\[
                            ([n_i]_*D_i)|_X .                          \tag{2}
\]
Allow also flat lines. **No three-term monad using those terms can have rank-five middle cohomology of character \(5+bZ|_X,\ b>0\), lifting over even one six-dimensional branch.** The bound on \(n_i\) depends only on \(D_i\). There is no bound on the ranks or number of terms. The maps need not come from the isogenies, nor do the terms need given lifts. This applies in particular to the signed presentation (1) at large \(N\), including after adding arbitrary canceling terms of the indicated kind.

## Integral interpolation

Use the relative Fourier transform \(\Phi\) from \(\mathcal B\) to the dual abelian scheme. It is invertible on \(K_0\) by the convolution proof in [the short complex calculation](TRANSFORM_TWISTS.md). Write \(p,q\) for the projections from their product to \(\mathcal B,\widehat{\mathcal B}\), and \(\mathcal L\) for the Poincare line. For \(n>0\) base change and the projection formula give
\[
                  \Phi([n]_*y_h)=q_!\big(\mathcal L^n\,p^*y_h\big).
\]
The \(n\)-th power comes from the biextension identity. All terms use perfect complexes and their integral classes. Now \((1-\mathcal L^N)^{33}=0\) in \(K_0\) on the product. Indeed the central fiber has dimension 32. For any 33 relatively generated lines one may choose sections without common zero there, and hence everywhere by properness over a local base. Their Koszul complex gives zero for the product of their line differences up to an invertible line. Write an arbitrary line difference as \(U V^{-1}-1=V^{-1}((U-1)-(V-1))\) for two sufficiently positive lines. This proves the identity. Multiply by \(\mathcal L p^*y_h\), push and invert the transform to obtain (1). In particular the 33 pushes suffice regardless of \(N\).

## An explicit condition using ordinary resolutions

For a central bundle \(D\) embed \(D\) into a sum of positive polar powers by dual generation. Repeat with the locally free quotient. Use sixteen terms,
\[
                  0\to D\to U^0\to U^1\to\cdots\to U^{15}
\]
exact up to the last term with locally free final cokernel. Do the same for \(D^\vee\). Let \(c(D)\) bound all polar exponents used. Flat twists are harmless. Take \(c(\mathcal O)=0\). A sufficient choice is
\[
                           \frac{c(D_i)}{n_i^2}<\frac12 .              \tag{3}
\]
On a common multiplication cover \([l]\) with \(n_i\mid l\), each pullback of \([n_i]_*D_i\) is the direct sum of \([l/n_i]^*\) of translates of \(D_i\). This follows from the disjoint graph description of the fiber product over the kernel of the isogeny. For the dual use the dual translates. Consequently the exponents in these coresolutions on the cover are bounded by \(l^2 c(D_i)/n_i^2\), with arbitrary flat factors. The initial injection and its dual counterpart bound the maximal slopes of the bundle and its dual on the normalization of every curve by \(c(D_i)/n_i^2\) times the degree of \(\theta\) downstairs. Pull any proposed subbundle to a component of the induced cover of the curve to see this. This proves the slope assertion.

For a product of two such factors tensor the coresolutions, including the final cokernels in degree 16. All terms in degrees below 16 are sums of line bundles. A twist by a negative Koszul power \(-st\theta\), \(s\ge1\), makes all their polar exponents strictly negative after pullback, since \(t\ge1\). They have cohomology only in degree 16 by duality and Kodaira vanishing. The total complex then has no cohomology below degree 16. Trace splitting on the finite cover implies the same vanishing downstairs. The same argument works for one factor. These vanishings pass through extensions and direct summands.

These facts give condition (3) of [the determinant test](HALVES.md) for the ambient terms. The allowed operations on \(X\) also lift to the ambient center. Flat lines extend by weak Lefschetz. At each step use the isomorphisms on Hom and first Ext from the Koszul vanishing to lift any idempotent or extension class. Products of endomorphisms are preserved, so idempotents stay idempotent. The new ambient term retains all the vanishings by exact sequences and direct summands. This proves the claim about the class of terms without imposing an extra ambient lifting hypothesis.

## The determinant would need at least one full polar degree

Suppose such a monad existed. By (1) of [the determinant test](HALVES.md) there is a nonzero section of the derived exterior power of degree \(k\le2\) of the ambient complex or its dual, twisted by \(L^{-1}\). On one half the class of \(L\) has degree coefficient \(\lambda=m+|n|\ge1\).

For each tensor of \(k\) factors use the same multiplication cover and then the addition isogeny from the two halves. The lines in the coresolution of the twisted tensor are external products of lines up to flat twist, since the involution is self-adjoint for the polarization. On the indicated half the degree coefficient is at most
\[
                 l^2\left(k\max_i \frac{c(D_i)}{n_i^2}-\lambda\right)<0 .
\]
This kills line cohomology below degree eight, regardless of the other half, by Kunneth and duality. It therefore kills cohomology of the twisted tensor below degree eight. As before this passes to all permitted operations. The tensor power of the three-term complex starts in degree \(-k\ge-2\). Thus even its hypercohomology vanishes below degree \(8-k\ge6\), including degree zero. The exterior power is a direct summand. This contradicts the determinant test.

[Check 171](receipts/171_small_push.json) checks (1) first in the truncated line ring over the integers, including steps much larger than the dimensions, then against torsion coefficients and all numerical push powers. It tests the two vanishing ranges on common covers and detects the loss of strictness at \(1/2\). The failure proved here concerns monads with these terms. A signed presentation in integral \(K_0\) gives no pair of maps by itself.
