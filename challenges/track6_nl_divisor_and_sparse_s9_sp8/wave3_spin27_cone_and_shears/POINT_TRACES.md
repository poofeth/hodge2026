# A degree test on the moving points

Use the [surface notation](SURFACE_TUBE.md), including \(L\), and use
the embedding by \(L\) itself. Extend the \(p=d-2\) sections cutting
the surface to coordinates of the embedding. Write them \(s_1,\ldots,s_p\).
Take one more coordinate \(s_0\), and write
\[
      x_i=s_i/s_0,\qquad z_j=s'_j/s_0
\]
for the normal coordinates and the remaining affine coordinates.
All point schemes in this note are away from \(s_0=0\). On each of
the finite schemes this just means avoiding its central points.

We can use the rectangular period rings
\(R=\mathbb C[t_0,\ldots,t_6]/(t_0^h,\ldots,t_6^h)\), which are cofinal
with the point jets. For any positive integers \(n_i\) set
\[
       Z=V(s_i^{n_i}:1\le i\le p)\subset\mathcal Y_R,\qquad
       Q=R[x_1,\ldots,x_p]/(x_i^{n_i}:1\le i\le p).
\]
Suppose \(P\) is a sum of disjoint graphs of points on \(Z\).
Each graph maps isomorphically to \(\operatorname{Spec}Q\) under \(x\).
Equivalently use a finite local complete intersection flat over
\(Q\) with distinct simple points on the central reduced surface.
Over the local Artin ring the idempotents lift, and each rank-one
algebra is the base. The graphs are cut by two equations since
the map to \(x\) is smooth of relative dimension two there. We can
include integer weights \(e_r\) on the graphs.

Suppose the class \(\sum_r e_r[\mathcal O_{P_r}]\) is the restriction
of a rank-zero determinant-trivial element of \(K_0(\mathcal Y_R)\).
Then for **every** polynomial \(f(z)\) of degree \(l\) we have
\[
      \boxed{\quad \sum_r e_r f(z(P_r(x)))\in R[x]_{\le l}
                                    \pmod{(x_i^{n_i})}.\quad}           \tag{1}
\]
Here the polynomial degree is total degree in the \(p\) variables
and \(R[x]_{\le l}\) denotes the image of that space. The statement
also holds for rational classes. The test is relative to the period
ring. It sees even the highest coefficient in each normal variable.
No bound on the number of points enters the proof.

## A class of two-forms

We explain the construction to avoid using a Chern comparison theorem
on a singular scheme. On either the ambient family or its closed
subscheme, there is a natural map
\[
  \ker(\operatorname{rk},\det)\ \longrightarrow\
  H^2(\mathcal K_2)\ \xrightarrow{d\log}\ H^2(\Omega^2_{/R}).
\]
For the first map use Zariski descent as in
[the point calculation](POINT_MOTION.md). Take the part of the sheaf
of K-theory spectra in homotopy degrees at least two. Its degree-zero
global homotopy is the indicated kernel, also on the ambient scheme.
Indeed the part in degrees at most one has first global homotopy the
global units, all of which lift. Its degree-zero group has the rank
and gluing determinant pieces, with rank lifted by trivial bundles.
Project the upper part to its degree-two sheaf placed in degree two.
This is functorial for restrictions by the natural map of K-theory
sheaves. The second map takes a symbol to \(d\log f\wedge d\log g\).
It is well defined by the local presentation in the point calculation
and the Steinberg relation.

For a graph cut by \(f_1,f_2\) the result is the image of the residue
\[
                        [df_1\wedge df_2/(f_1 f_2)] .
\]
Indeed the two boundaries of the symbol of the equations give the
Koszul complex, as in the derivation of (6) in the point calculation.
The possible common orientation sign will cancel from the vanishing
below. This argument requires neither an identification with Chow
groups on a nonreduced surface nor any particular normalization of
the Atiyah class.

## Testing one coefficient

We can decrease the \(n_i\) at will. Derived restriction gives the
ordinary restricted point complexes, by the two graph equations, or
by their flatness over \(Q\). Fix a multi-index \(\alpha\) in the original
box with \(|\alpha|>l\) and now take \(n_i=\alpha_i+1\). Put
\(N=\sum_i n_i=p+|\alpha|\). The relative dualizing line on \(Z\) is
\(\omega_{\mathcal Y_R/R}(NL)|_Z\), where \(NL\) denotes \(L^N\).

Homogenize \(f\) to degree \(l\) using \(s_0\), obtaining \(F\).
The following \(p\)-form has twist \(N\) on the ambient family:
\[
  \sigma=F s_0^{|\alpha|-1-l}
          \sum_{i=0}^p(-1)^i s_i
             ds_0\wedge\cdots\wedge\widehat{ds_i}\wedge\cdots\wedge ds_p .
\]
It is global by the alternating expression in any local frame. In
the frame \(s_0\) it reads \(f(z)\,dx_1\wedge\cdots\wedge dx_p\).
Wedging with it defines a map from \(\Omega^2_{Z/R}\) to the relative
dualizing line. Indeed the relations from \(d(s_i^{n_i})\) map to
zero where \(s_0\ne0\), and then on all of \(Z\) since \(s_0\) is a
nonzero divisor on this complete intersection. We choose \(s_0\)
not identically zero on any surface component.

The trace of the image of the two-form class on \(Z\) vanishes.
The class before restriction comes from the ambient scheme, and
wedging there gives a class of \(H^2(\omega_{\mathcal Y_R/R}(NL))\).
The trace for the complete intersection factors through the connecting
map to \(H^d(\omega_{\mathcal Y_R/R})\) of the Koszul resolution,
which kills this restriction. To see the factorization, dualize the
restriction of the unit to the complete intersection using the Koszul
resolution. The dual complex has only its last cohomology, the stated
dualizing line, and its map to the ambient dualizing complex is the
iterated boundary. One can use ordinary duality over \(\mathbb C\)
here, identifying the dual of \(R\) with \(R\) via the top coefficient
functional. Test all multiples by elements of \(R\) to get vanishing
in \(R\).

At a graph take \(x,f_1,f_2\) as local coordinates relative to \(R\)
in the completion. The wedge in the residue is
\(f(z)dx_1\wedge\cdots\wedge dx_p\wedge df_1\wedge df_2\).
The successive denominators are \(x_i^{\alpha_i+1},f_1,f_2\).
The trace therefore reads off exactly
\[
                  [x^\alpha]\, f(z(P_r(x))) .
\]
This is the complete intersection coefficient rule, obtained by
taking the residues in the two last coordinates first and the
coefficient of \(x_i^{\alpha_i}\) in each of the others. Equivalently
use the dual bases \(x^\beta,x^{\alpha-\beta}\) of the Artin algebra
with this trace. The coordinates in the numerator remove the local
Jacobian. In particular there are no unspecified scalar weights on
different graphs. Summing gives (1).

[Check 215](receipts/215_point_traces.json) tests the coefficient,
the frame change, the first forbidden degree and loss of information
if the final power in each normal direction is omitted.
