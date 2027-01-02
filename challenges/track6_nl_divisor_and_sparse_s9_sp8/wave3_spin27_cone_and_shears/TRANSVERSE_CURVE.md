# A slope bound from a small singular determinant

Use the central fourfold, five columns of arbitrary twists and
notation of [the corank calculation](CORANK_CURVE.md).
Suppose the determinant divisor has only isolated singularities,
or that in addition it has finitely many disjoint smooth
singular curves with constant transverse type
\[
                         xy-z^N=0,\qquad N\ge2                       \tag{1}
\]
at every point. This means local analytic coordinates \(x,y,z,t\)
with \(t\) along the curve. The integer \(N\) may vary between
curves. The isolated singularities can be arbitrary. Then
\[
                   \boxed{\quad
                      \mu_{\max,H}(V)\le3(m+\kappa).\quad}             \tag{2}
\]
Only the determinant degree and the canonical degree occur.
No section needs to lift even to the first period jet.
For bounded central maximal slope along a sequence, the
existence of such frames with bounded \(m\) is also necessary.
Indeed boundedness with the fixed polynomial gives one uniform
twist for generation. Five general sections at that twist have
transverse rank strata. The only singularities are ordinary
nodes at corank two, as in [the determinant argument](JETS.md).

Consequently for the original rank-five question it suffices
to find a small determinant of this kind even if the positive
and negative column twists are initially uncontrolled. If
the ordinary class criterion fails, [the fourth-power test](LINEAR_COST.md)
forces \(3(m+\kappa)+1\ge(\log h/C)^{1/4}\) for every such
central frame at order \(h\).

## What happens along a transverse singular curve

The corank-at-least-two scheme \(C\) is contained in the
Jacobian scheme of \(D\), by differentiating the determinant.
Along a singular curve \(T\) let \(a=\deg_H T\).
The part of \(C\) there is either empty or a thickened curve
of the form
\[
                   (x,y,z^\ell),\qquad 1\le\ell\le N/2.               \tag{3}
\]
There are no extra embedded points on it.

Here are details valid for arbitrary matrices. The completed
local ring of \(D\) is the invariant ring in
\(\mathbb C[[u,v,t]]\) of the cyclic action
\((u,v,t)\mapsto(\zeta u,\zeta^{-1}v,t)\), using
\(x=u^N,y=v^N,z=uv\). This follows from invariant monomials.
The action is free off \(u=v=0\). The cokernel \(Q\) of
the five columns is reflexive of rank one on this normal
threefold, by its maximal depth and generic rank. Pull back
the line off the singular curve to the free cover. It extends
as a reflexive line on the regular local scheme and is free by
factoriality. Explicitly take the reflexive hull of the finite
pullback. The cyclic action extends there. Average a generator
with the character of its residue to obtain an eigenvector
still generating by Nakayama. By descent on the free locus
and reflexivity, \(Q\) is one of the character modules.
Those modules are themselves reflexive since they are
direct summands of a maximal Cohen-Macaulay finite cover.

The trivial character gives a locally free module. The
nontrivial character \(j\) has generators \(u^j,v^{N-j}\).
As a module over the ambient power series ring a relation
matrix is
\[
                  \begin{pmatrix}
                      y&-z^{N-j}\\
                      -z^j&x
                  \end{pmatrix}.
\]
Indeed the two columns are relations and the determinant is
the equation. The presented module has depth three, is
torsion-free of rank one on \(D\), and maps onto the character
module, so this is the full presentation. The first Fitting
ideal is \((x,y,z^{\min(j,N-j)})\). It agrees with that of
the five-column presentation by independence of Fitting ideals.
Completion is faithfully flat. Thus (3) holds locally on \(T\).
In particular the multiplicity cannot jump at a point since
the completed scheme there is free of that multiplicity
over the smooth curve coordinate. Equivalently the ideal (3)
in analytic coordinates can be tested after completion.
On the connected curve use the same \(\ell\).

## The exact contribution of the curve

The contribution to the left of (1) in the corank calculation
is
\[
                      m a\,\ell(1-\ell/N) .                           \tag{4}
\]
For \(N=2\), the Hessian on \(N_{T/X}\) is nondegenerate
with values in \(\mathcal O_T(D)\), so
\(\deg\det N_{T/X}=3ma/2\). Formula (4) follows by adjunction
since \(\ell=1\).

For \(N>2\) let \(P\) be the line kernel of the normal Hessian.
The determinant degree of the rank-two quotient is \(ma\).
Also \(P^N=\mathcal O_T(D)\). To verify the latter claim, write
a coordinate change as
\[
                  XY-Z^N=g(xy-z^N)
\]
with \(g\) a unit. Along \(x=y=0\), \(Z\) starts with
\(\lambda z\), \(\lambda\ne0\), by preservation of the Hessian
kernel. The normal derivative matrix of \(X,Y\) in \(x,y\)
is invertible there near the curve. Differentiating in \(x,y\)
gives \(X,Y=O(z^{N-1})\) on this axis. Comparing the coefficient
of \(z^N\) now gives \(\lambda^N=g|_T\).
These are the transition rules of the claimed line identity.
In particular
\[
             2g(T)-2=(\kappa+m+m/N)a
\]
by adjunction. The layers of the thickening (3) over its reduced
curve have lines \(P^{-j}\), \(0\le j<\ell\), by the leading
coefficient of the same change of coordinates. Its Euler
characteristic is therefore
\[
        \ell(1-g(T))-\frac{\ell(\ell-1)}2\,ma/N .
\]
Add twice this value and \((2m+\kappa)\ell a\) to obtain (4).

## Bounding the total by three derivatives

The bundle \(T_X\otimes K_X=\Omega_X^3\) is generated by
restrictions of forms from the abelian variety. Thus evaluating
the derivative of the defining equation on its sections gives
sections of \(\mathcal O_D(D+K_X)\) generating the Jacobian
ideal with that twist. The equations are intrinsic on \(D\).
In the local model (1) the Jacobian scheme has length \(N-1\)
transversely to the curve.

Take two general sections from this system. Their intersection
on the threefold \(D\) is pure of dimension one since the
base locus has dimension at most one. It has \(H\)-degree
\(m(m+\kappa)^2 h_X\). The contribution on the singular
curves is at least \(\sum_T(N_T-1)\deg_H T\), by the surjection
to the Jacobian scheme at their generic points. On the remaining
cycle intersect with a third general section of the system.
This gives an upper bound on the total isolated Jacobian
length of
\[
       (m+\kappa)\left(m(m+\kappa)^2h_X-
                         \sum_T(N_T-1)\deg_H T\right).
\]
Indeed near each isolated singular point none of the removed
components occurs and the three-section quotient surjects
onto the Jacobian quotient. The first two sections form a
regular sequence, so the local intersection multiplicities
of the third on the remaining cycle compute these lengths
before the surjection. The third meets that cycle properly
since no remaining component is contained in the base locus.

The isolated contribution of \(C\) is at most this bound.
Formula (4) on the removed curves costs at most
\(m\sum_T(N_T-1)\deg_H T\), including the case of no corank
loss there. Thus \(J\le h_X m(m+\kappa)^3\). Use (2) of
[the corank calculation](CORANK_CURVE.md) and \(12^{1/4}<2\)
to get (2). This argument does not handle arbitrary singular
curves or a surface of singularities.

[Check 253](receipts/253_transverse_curve.json) verifies the
character modules, lengths and contributions, including an
independent family of two by two matrices with prescribed
transverse powers. One control drops the nilpotent layers and
another omits the isolated contribution.
