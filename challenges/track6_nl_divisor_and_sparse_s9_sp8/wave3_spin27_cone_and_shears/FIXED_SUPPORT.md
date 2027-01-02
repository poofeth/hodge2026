# Putting all the point jets on one set of surfaces

Use the fourfold \(X\) of [the determinant construction](JETS.md) and its family
\(X_h=\mathcal X_{A_h}\) over \(A_h=\mathbb C[[t_0,\ldots,t_6]]/\mathfrak m^h\).
Let \(z_h=y_h^0|_{X_h}\) be the integral rank-zero class of [the tower](TOWER.md)
on this jet. It has trivial determinant. Here \(K^T\) means the K-theory of
perfect complexes acyclic off the indicated closed set \(T\).

Choose a finite list of symmetric very ample lines on \(B=E_i^{16}\)
spanning the rational divisor classes modulo numerical equivalence. Their
classes may all be taken in **any given open cone** inside the ample cone.
Indeed one can use an integral point in that cone, add a basis one element
at a time to a sufficiently big multiple, then take very ample powers.
Use two independent lists of general sections of the same lines restricted
to \(X\), with zero divisors \(D_i,E_j\). Put \(D=\sum D_i,\ E=\sum E_j\) and
\[
                    T=D\cap E=\bigcup_{i,j} S_{ij},\qquad
                    S_{ij}=D_i\cap E_j.
\]
The surfaces are smooth and irreducible, by Bertini and connectedness.
The divisors are on the **center**. They need not lift.

There are a single integer \(m>0\) and compatible integral classes
\[
             \gamma_h\in K_0^T(X_h),\qquad
             \operatorname{image}(\gamma_h)=m z_h.                    \tag{1}
\]
Moreover any one central supported lift of \(m z_1\) may be prescribed.
In particular we can fix all the signed generic multiplicities.

## The class at the center

The rational central Chow Chern character of \(z_1\) is a sum of products
of two symmetric divisor classes, by [the descent proof](DESCENT.md).
The chosen ample classes span those divisor classes in rational Chow in
degree one, since symmetric algebraically trivial lines have order at most
two. In rational \(K_0(X)\) we can use \(\log [L]\) to represent a divisor,
with the series truncated above degree four in \([L]-1\). The character
is an isomorphism on this smooth projective variety. In each product use
the first list of sections for one factor and the second for the other.
Then \(([L_i]-1)([L_j]-1)\) is the class of the Koszul complex of the two
sections tensored by \(L_i L_j\), supported on \(S_{ij}\). Multiply it by
the remaining polynomial in the lines. Clearing denominators and killing
one central torsion discrepancy gives the desired integral supported lift.
For example the coefficient denominators in the product of two logs
through total degree four divide 12, before accounting for the divisor
coefficients and central torsion.

## Two affine opens

Let \(U_h=X_h\setminus T\). It is the union of the complements of \(D\) and
\(E\), denoted \(P_h,Q_h\), with intersection \(W_h\). All three are affine.
At the center this follows from ampleness. A nilpotent thickening preserves
affineness, for instance by the cohomological criterion and the filtration by
the nilpotent ideal. We use localization for perfect complexes and the
Mayer-Vietoris sequence of these two opens, as in
[Thomason and Trobaugh, Theorems 7.4 and 8.1](https://www.preschema.com/teaching/2020-ss/kdescent/refs/Thomason-Trobaugh%20-%20Higher%20algebraic%20K-theory%20of%20schemes.pdf).

Here are the facts needed about reduction modulo a nilpotent ideal \(I\)
of a commutative ring \(R\). On \(K_0\) reduction is an isomorphism by
lifting projectives. On \(K_1\) it is onto by lifting invertible matrices.
The relative \(K_1(R,I)\) is exactly \(1+I\) by determinant. Indeed in
the presentation by congruence matrices modulo relative elementary
matrices, eliminate off-diagonal entries using pivots in \(1+I\).
A diagonal pair \((u,u^{-1})\) for \(u\in1+I\) is relatively elementary.
Write it as \(w(u)w(1)^{-1}\) with
\(w(u)=e_{12}(u)e_{21}(-u^{-1})e_{12}(u)\) and take differences of the
three factors in the normal subgroup. See also
[Weibel, The K-book, III Section 2](https://sites.math.rutgers.edu/~weibel/Kbook/Kbook.pdf).
Consequently the relative group maps injectively to \(K_1(R)\),
\(SK_1\) reduces isomorphically and **\(K_2\) reduces surjectively**.

First, the kernel of reduction on \(K_0(U_h)\) is detected by the determinant.
For a class zero at level \(h-1\), the two affine restrictions are zero.
Thus the class comes by the boundary from \(K_1(W_h)\). Its reduction
there is a difference from the two smaller affine opens. Lift and subtract
that difference to get a congruence unit on the overlap. The boundary
is the class of the line glued by this unit minus the trivial line, up to
the overall boundary sign. Hence trivial determinant gives zero.

Second, \(K_1(U_h)\to K_1(U_{h-1})\) is onto. Lift the two \(SK_1\)
components of the affine restrictions. They still agree on the overlap
by injectivity. The determinant is a single global unit, which lifts.
Indeed sections of the structure sheaf extend across \(T\) by depth at
least two there, also over the Artin bases by the filtration with smooth
central quotients. All global functions are from the base by the same
filtration and \(H^0(X,\mathcal O_X)=\mathbb C\). The two matching lifts give
a class on \(U_h\) by Mayer-Vietoris. Its difference from the desired class
after reduction comes from \(K_2(W_{h-1})\), so lifts by the affine result.

## Induction with supports

The restrictions of \(m z_h\) to \(U_h\) vanish by induction and the first
assertion. Localization gives some lift to \(K_0^T(X_h)\). Its restriction
one order lower differs from the prescribed lift by a boundary from
\(K_1(U_{h-1})\). Lift that boundary by the second assertion and correct.
This proves (1). The statement concerns classes. It gives no bound on the
numbers or sizes of the cohomology modules of representative complexes.

[Check 200](receipts/200_fixed_support.json) tests the truncated logarithms,
the spanning argument and the congruence elimination, including a missed
diagonal unit and an omitted mixed term.
