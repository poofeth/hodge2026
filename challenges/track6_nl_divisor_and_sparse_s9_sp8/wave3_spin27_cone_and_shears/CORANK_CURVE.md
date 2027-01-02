# Five columns of arbitrary twists on the central fourfold

Let \(X\) be the fourfold, \(H=e\theta\) a very ample class
with chosen line, \(h_X=\int_X H^4\), and \(K_X\equiv\kappa H\).
Take a bundle \(V\) of rank five with central character
\(5+bZ,\ b>0\). Consider **only on this center** an injection
\[
       g:A=\bigoplus_{i=1}^5 H^{a_i}P_i\longrightarrow V
\]
that is an isomorphism at the generic point. The \(P_i\) are
arbitrary flat lines. No sign or bound on the integers \(a_i\)
is assumed. Write
\[
       D=V(\det g),\qquad m=-\sum_i a_i,\qquad
       s=\sum_i a_i^2,\qquad v=\sum_i a_i^3 .
\]
Here \(D\) has class \(mH\). We have \(m>0\), since otherwise
the determinant would be invertible and a split sum would have
the prescribed nonpolar character.

Let \(C\) be the **scheme** cut by the four-row minors of \(g\).
Suppose \(\dim C\le1\), allowing the empty scheme. Let \(C_1\)
be its pure curve part, obtained by killing the maximal finite
length subsheaf of \(\mathcal O_C\). Denote the length removed
by \(l\) and put \(d_1=\deg_H C_1\). Use zero for every contribution
of an empty scheme. Then
\[
\begin{split}
  l+2\chi(\mathcal O_{C_1})+(2m+\kappa)d_1
     =h_X\left(
       \frac{m^4}{12}+\frac{s^2}4+\frac{mv}3+
         \frac{8bs}{5e^2}+\frac{176b^2}{65e^4}\right).               \tag{1}
\end{split}
\]
This formula does not require a reduced determinant or curve.
For isolated corank loss the left side is just length. For
positive dimensional corank loss the Euler term matters.

There is also a direct slope bound. With \(J\) denoting the
left side of (1),
\[
        \mu_{\max,H}(V)
        \ \le\ m+\sqrt{s}
        \ \le\ m+\max\left\{2m,(12J/h_X)^{1/4}\right\}.              \tag{2}
\]
Indeed the adjugate embeds \(V\) into \(A(D)\). For the
second bound use \(|v|\le s^{3/2}\). When \(\sqrt{s}\ge2m\)
the quartic expression in (1) is at least \(s^2/12\). Moreover
\(J>0\), since
\(m^4+3s^2-4ms^{3/2}=(m-\sqrt{s})^2(m^2+2m\sqrt{s}+3s)\).
For comparison a large positive \(a_i\) also gives the lower
bound \(a_i\) on the maximal slope.

Thus if \(m\) is bounded, large central twists must be paid
for by large \(J\). This concerns exact joined representatives
without assuming that **any** of the five sections lift. See
[the isolated and curve cases](TRANSVERSE_CURVE.md) for bounds
using just the determinant and its singularities.

## The two-term resolution on the divisor

Put \(i:D\to X\) and write the cokernel as \(i_*Q\). Indeed
the adjugate shows that the determinant kills the cokernel.
The length-one resolution makes \(Q\) maximal Cohen-Macaulay
on the Gorenstein hypersurface. The adjugate and \(g\) give
the periodic locally free resolution on \(D\), twisted by
\(-D\) every two steps. For example, to check exactness lift
a relation \(g u=0\) from \(D\) locally to \(g u=f v\) on \(X\)
for the equation \(f\), and cancel \(f\) after applying
the adjugate. The same proof works in the other order.

The bundle \(Q\) off \(C\) has rank one there, by a unit
minor of size four. Thus \(\mathcal End_D Q=\mathcal O_D\).
In detail both sheaves have depth at least two along \(C\)
since its codimension on \(D\) is at least two. For the endomorphism
sheaf, express it as the kernel of a map between finite sums
of \(Q\) locally and use depth of the image, which embeds
in a sum of \(Q\)'s. Now extend the equality across \(C\).
This does not require \(D\) to be normal.

Use the following complex on \(D\), in degrees zero to three,
with restrictions of \(A,V\) implicit:
\[
   \mathcal O_D\longrightarrow V^\vee\otimes Q
      \longrightarrow A^\vee\otimes Q
                    \longrightarrow\mathcal O_D(D).                  \tag{3}
\]
The first map uses the quotient, the middle map is composition
with \(g\), and the last map is composition with the adjugate.
That composition factors through \(Q(-D)\to Q\), giving the
displayed last term. Its image is the ideal of \(C\) twisted
by \(D\). Locally test on elementary maps sending one generator
of \(A\) to a generator of \(Q\) coming from \(V\). Off \(C\)
the scalar obtained is the corresponding cofactor, by the
rank-one factorization of the adjugate. Both scalars extend
uniquely over \(C\). All cofactors occur and the elementary
maps generate.

The first two terms are exact by the endomorphism computation.
The cohomology in degree two is
\(E=\mathcal Ext_D^1(Q,Q)\) by the periodic resolution.
The cohomology in degree three is \(\mathcal O_C(D)\).

## The correction in degree two

We claim
\[
             E\simeq\mathcal Ext_D^2(\mathcal O_C,\mathcal O_D)
                     =\omega_{C_1}(-K_D).                            \tag{4}
\]
Here is an account of the duality and the twists. Write
\(Q'=Q^\vee(D)\), the cokernel of
\(V^\vee\to A^\vee\) on \(X\), pushed from \(D\).
The identification follows by dualizing the length-one
resolution and using the one-equation duality for \(D\).
In local frames the pairing \(Q'\otimes Q\to\mathcal O_D(D)\)
is the adjugate pairing.

All terms of (3) have zero higher sheaf Ext into \(\mathcal O_D\)
by maximal depth or by the dual periodic resolution. The dual
complex is (3) for the transposed presentation, twisted by
\(-D\) and placed in degrees minus three to zero. Indeed its
first map is the quotient \(A^\vee\to Q'\) tensored by \(-D\)
in Hom notation, by the adjugate pairing. The middle map
is transposed and the last follows by the same pairing.
Signs can be removed by scalar basis changes.
Its cohomology in degree minus one is therefore
\(\mathcal Ext_D^1(Q',Q')(-D)\).
Duality of maximal Cohen-Macaulay modules gives
\(\mathcal Ext_D^1(Q',Q')\simeq E\). Explicitly dualize
extensions, whose middle terms still have maximal depth,
and tensor back by \(D\). Biduality makes this invertible.

In the spectral sequence dualizing the cohomology of (3),
the only possible term in degree minus one is
\(\mathcal Ext_D^2(\mathcal O_C(D),\mathcal O_D)\).
Indeed \(E\) is supported on \(C\), so its sheaf Ext in
degrees zero and one vanishes by codimension in the
Cohen-Macaulay \(D\). There is no incoming or outgoing
differential at this term. This proves the first equality
in (4). The finite length part has no sheaf Ext through
degree two. The pure one-dimensional quotient is
Cohen-Macaulay and its canonical module gives the second
equality by duality. In particular
\(\chi(E)=-\chi(\mathcal O_{C_1}(K_D))\).

## Euler characteristic on the fourfold

The Euler characteristic of the negative of (3) is
\[
 \chi(\mathcal O_C(D))-\chi(E)
       =l+2\chi(\mathcal O_{C_1})+(2m+\kappa)d_1 .
\]
On \(X\) its class is
\[
       (V-A)^\vee(V-A)+[\mathcal O_X(D)]+[\mathcal O_X(-D)]-2.
\]
Here dual on the virtual class means dualize the two bundles
and subtract. Put \(M=mH\) and \(v_j=\operatorname{ch}_j(V-A)\).
The character vanishes through degree three and its degree-four
piece is
\[
                        M^4/12+v_2^2-2M v_3 .
\]
Use \(v_2=bZ-sH^2/2,\ v_3=-vH^3/6\) and the
[fourfold intersections](SLICE.md)
\(\int ZH^2/h_X=-8/(5e^2),\ \int Z^2/h_X=176/(65e^4)\).
Riemann-Roch now gives (1).

[Check 252](receipts/252_corank_curve.json) verifies the virtual
dual, top-degree identity, both signs in the Euler correction and
the slope bound. For an independent
family take a symmetric two by two block of sections on
\(\mathbb P^4\), with degrees \(a,b,b,2b-a\). The corank scheme
is the complete intersection of the three independent entries
of degrees \(a,b,2b-a\) for general sections. Adjunction gives
the same Euler correction as the virtual bundle computation.
