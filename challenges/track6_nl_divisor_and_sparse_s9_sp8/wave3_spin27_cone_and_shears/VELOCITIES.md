# Recovering separate motions on the central components

Let \(Y\) be the central fourfold or sixteenfold, \(p=\dim Y-2\),
and use the fixed embedding by \(L\) of [the point test](POINT_TRACES.md).
Fix a first-order period direction \(\epsilon\), so the base is
\(\mathbb C[\epsilon]/\epsilon^2\). Write
\[
             \mathcal V=\Omega^1_{\mathcal Y_\epsilon/\mathbb C}|_Y .
\]
It has rank \(p+3\) and determinant \(\omega_Y\), using \(d\epsilon\).
Let \(T_i\subset Y\) be smooth subvarieties of codimension two, each
meeting the testing surface \(S\) transversely in distinct points,
all different for different \(i\). Put
\[
   N_i=(\ker(\mathcal V|_{T_i}\longrightarrow\Omega^1_{T_i}))^\vee,
   \qquad G_i=\omega_{T_i}\otimes N_i^\vee .
\]
There is a surjection \(N_i\to\mathcal O_{T_i}\) given by \(d\epsilon\).
The target records the change in the period parameter.

Choose \(s_0\) nonzero at the points, and let
\(\pi_i:T_i\to\mathbb P^p\) use \(s_0,\ldots,s_p\). These maps are
finite since the system has no base points and \(L\) is ample.
They are flat since the source is smooth of the same dimension
as the target, and etale near \(x=0\) by transversality. Let
\[
     U=\bigoplus_i\pi_{i*}G_i .
\]
Suppose for one integer \(l\ge p+1\) that

1. \(U(l)\) is zero-regular on \(\mathbb P^p\), and
2. the map \(H^0(Y,\bigwedge^{p+1}\mathcal V(l))\to H^0(\mathbb P^p,U(l))\)
   is onto.

The second map uses the natural exterior quotient to \(G_i\). Indeed
modulo terms with two conormal factors, a \((p+1)\)-form along \(T_i\)
has one conormal and \(p\) tangential factors. Parentheses denote twists
by \(L\) upstairs and \(\mathcal O(1)\) downstairs.

Take any normal thickness \(n\) such that
\[
                            n\ge l-p+2 .                              \tag{1}
\]
On \(V(s_1^n,\ldots,s_p^n)\) over the dual numbers, suppose the
following data exist.

* A set of graphs reducing on the **whole central thickness** to
  the intersections with the \(T_i\). Each graph from \(T_i\) has the
  same nonzero weight \(e_i\), which may have either sign.
* Their weighted K-class is restricted from a rank-zero
  determinant-trivial class on \(\mathcal Y_\epsilon\).

Then **each \(T_i\) lifts as a subvariety to this first-order family**.
The proof does not require disjointness of the full \(T_i\), or
smoothness of their union.

## The absolute differential calculation

At each graph take the derivative in \(\epsilon\) with \(x\) held
fixed. This gives a normal velocity \(\nu\) in \(N_i\) along the
central graph with \(d\epsilon(\nu)=1\). For instance act on local
functions on \(\mathcal Y_\epsilon\) by taking their
\(\epsilon\)-coefficient in the graph ring. This gives a derivation
over \(\mathbb C\) relative to the central evaluation, hence the
stated normal class. Work modulo \(x_j^{n-1}\) so that differentiation
of any central graph lift in the \(x\)-directions is unambiguous.

For \(\phi=(\phi_i)\in H^0(U(l))\) write in the \(s_0\) frame
\[
       q(\phi)=\sum_{i,r}e_i\,
           \frac{\langle\phi_i,\nu_{ir}\rangle}{dx_1\wedge\cdots\wedge dx_p}
                      \pmod{(x_j^{n-1})}.
\]
The sum is over the local sheets. This is the finite trace on
top forms over the etale neighborhood with the indicated weights.
We claim that \(q(\phi)\) has degree at most \(l-p-1\) in the box.

Lift \(\phi\) to a section \(\sigma\) on \(Y\) by hypothesis 2.
Use the class of two-forms in [the point test](POINT_TRACES.md),
this time with **absolute** differentials over \(\mathbb C\), and
restrict the coefficients to the center after taking the differentials.
In particular the \(d\epsilon\) direction survives. For an index
\(\alpha_j\le n-2\) with \(|\alpha|\ge l-p\), decrease the powers to
\(n_j=\alpha_j+2\). On this central complete intersection wedge the
two-form with
\[
                    \sigma\,\Big(\prod_j s_j\Big)s_0^{|\alpha|+p-l}.
\]
Its twist is \(\sum n_j\). The extra product kills every relation from
\(d(s_j^{n_j})\), including the term from the change of the cut itself.
Indeed the absolute forms of the thickened family restricted to the
center are the exterior quotient of \(\mathcal V\) by these differential
relations. Wedging lands in the dualizing line by the determinant
identity. Again the trace is zero since the two-form class and the
test before restriction are ambient.

On each sheet take coordinates \(x_1,\ldots,x_p,f_1,f_2,\epsilon\)
in the total first-order sense, with \(f_1,f_2\) the graph equations.
The differentials are a basis of \(\mathcal V\) there. Wedging
\(\sigma\) with the two numerators \(df_1,df_2\) in the graph residue
evaluates it on the \(p\) tangents to the central graph and its
velocity, up to the same orientation sign on every graph. In the
dualizing line the last differential \(d\epsilon\) is removed.
The extra product lowers the \(p\) denominators from \(x_j^{\alpha_j+2}\)
to \(x_j^{\alpha_j+1}\). Thus the trace reads off
\([x^\alpha]q(\phi)\), which proves the claim.

## From polynomials to a lifted component

The claim defines a linear map
\[
    H^0(U(l))\longrightarrow H^0(\mathbb P^p,\omega_{\mathbb P^p}(l))
\]
by homogenizing the polynomials. The degree bound and (1) give
uniqueness. It respects every linear relation among generating
sections with linear form coefficients. Indeed the resulting relation
vanishes in the box by the trace formula, and its degree is at most
\(l-p<n-1\). Thus it vanishes identically.

By [Castelnuovo-Mumford regularity](https://stacks.math.columbia.edu/tag/089X),
\(U(l)\) is generated. Its evaluation kernel is one-regular. This
follows from the evaluation sequence, using the identity on global
sections for the first cohomology and zero-regularity for the others.
So the kernel is generated after twisting by one. Respecting the linear
relations gives a sheaf map \(U\to\omega_{\mathbb P^p}\).

For a finite map between these smooth varieties the trace on top
forms identifies
\[
     \operatorname{Hom}_{\mathbb P^p}(\pi_{i*}G_i,\omega_{\mathbb P^p})
                  =H^0(T_i,N_i).
\]
For clarity one can check this over the etale locus, then at the
generic points of the branch divisors. At a general smooth point
of such a divisor, in complex local coordinates the map on each
branch is \((u,y)\mapsto(u^e,y)\). Indeed take a local equation
of the reduced inverse divisor, absorb the unit by an \(e\)-th
root, and use the unramified coordinates along the divisor.
For top forms the usual field trace divides by \(e u^{e-1}\)
before summing. The bases \(u^j\) and \(u^{e-1-j}du\),
\(0\le j<e\), pair perfectly over the target, with the common
remaining differentials understood. This gives the asserted
duality in codimension one and hence everywhere by local freeness
and normality.

Consequently the sheaf map gives sections of the \(N_i\). On the
box they are exactly \(e_i\nu_{ir}\), since the sheets there are
etale and the evaluations generate. Their \(d\epsilon\)-components
are constant \(e_i\) on the projective connected components, each
of which meets the testing fiber. Divide by \(e_i\) to obtain a
section over every \(T_i\) projecting to one. This is precisely
a first-order embedded lift. Locally subtract the section's values
times \(\epsilon\) from the two lifted defining equations. The new
ideals agree by the conormal transformation law, and their quotients
are flat by regularity on the center. This proves the assertion.

[Check 217](receipts/217_velocities.json) tests the conormal pairing,
the shift in the trace bound, relations just outside the available
box and the local trace along a ramification divisor.
