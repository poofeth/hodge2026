# Any integral modification divisor

On the very general fourfold of [the reduced surface bound](REDUCED_SURFACES.md), \(t\ge6\), take \(H=e\theta,\ e>12t\). In [the bounded surface criterion](SURFACE_DEFECT.md), if the modification divisor \(Y\) is **integral**, the degree inequality (1) there can be dropped. The line quotient is arbitrary. The surface where evaluation fails can have any bounded degree, with the maximal minors reduced at its generic points. In particular this applies to singular, even nonnormal, integral \(Y\). There are no depth conditions on unions of surface components.

Thus these data at arbitrarily large orders with \(u\to\infty\) imply bounded rank-five representatives of the exact integral class at arbitrarily large orders. The reverse direction can use smooth divisors by the construction with [two columns](SMALL_DIVISOR.md). No such unbounded sequence at nonzero primitive coefficient is constructed here.

We use a geometric inequality that is independent of the lifting problem. All brackets denote integration on \(X\) divided by \(V=\int_X H^4\). Write \(\gamma(S)=\langle H^2[S]\rangle\), and use additive notation for divisor classes.

## Projection of a reduced surface in an integral divisor

Let \(Y\) be integral with class \(qH\), \(q>0\). For any nonempty reduced pure surface \(S\subset Y\), define \(A\in H^2(X,\mathbb Q)\) by hard Lefschetz,
\[
                      H[S]=qH^2 A .
\]
This is a rational divisor class. Then
\[
                 \boxed{\quad v_A=\langle H^2 A^2\rangle
                                             >-\gamma(S).\quad}       \tag{1}
\]
The strict inequality matters. We first prove the weak bound by blowing up curves on a threefold section, including the contribution of singular points.

Choose a sufficiently general smooth \(T\in |H|\) on \(X\). Put \(D=Y\cap T\), an integral surface, and write \(S\cap T=\bigcup C_i\) with one integral curve for each component. Write \(h_i=H C_i\), \(m_i\ge1\) for the order of \(D\) along that curve in \(T\), and \(g_i\) for its geometric genus. Adjunction on resolutions of the components of \(S\), as in [the canonical degree bound](REDUCED_SURFACES.md), gives
\[
         b_i=2g_i-2-K_T C_i\ \ge\ 0,\qquad K_T=(1+12t/e)H .           \tag{2}
\]
Equality for \(i\) implies that its surface component is a section of an abelian surface quotient fiber by \(X\).

Resolve the reduced curve union by successive blowups of points in the smooth threefold, stopping when the strict transforms of the curves are smooth and disjoint. For instance blow up a singular point of the current reduced curve. Restriction to the strict transform is finite and birational since its exceptional set on the curve is finite. It is not an isomorphism, as the point ideal would be invertible and the curve regular there. Thus the finite length of the difference from normalization decreases. At each such point \(p\) record the multiplicity \(n_{pi}\) of each current curve, zero for one not passing through the point, and the multiplicity \(k_p\) of the current strict transform of \(D\). Write \(n_p=\sum_i n_{pi}\). In the final threefold use \(P_p\) for the **total pullback** of the corresponding exceptional divisor. Finally blow up the disjoint smooth curves and denote the new exceptional divisors by \(E_i\). All classes are pulled to the final space, and \(D'\) is the final strict transform of \(D\).

Take on \(D'\) the restriction of
\[
            B=\sum_i \frac{E_i}{m_i}
                          +\sum_p\frac{n_p}{k_p}P_p .                \tag{3}
\]
On any smooth resolution of \(D'\) use its pullback. For every divisor \(J\) from \(X\),
\[
             (B-J)^2|_{D'}=B^2|_{D'}-2\sum_i J C_i
                                               +q\int_X H^2J^2 .
\]
Indeed \(E_i|_{D'}\) projects to \(m_i C_i\), and the \(P_p\) project to points. In particular \(B-A\) is perpendicular to all the ambient classes, including the big nef \(H\). Hodge index gives
\[
                           qVv_A\ \ge\ B^2|_{D'} .                     \tag{4}
\]
No smoothness of the divisor on the original curves is used.

Here are the intersections on the right side. Before the curve blowups the canonical class has gained \(2\sum P_p\), and the strict transform of \(D\) has lost \(\sum k_pP_p\). Each pulled point exceptional has degree \(n_{pi}\) on the final transform of curve \(i\). On blowing up a smooth curve with exceptional \(E\), the square of \(E\) pushes to minus the curve and its cube is minus the normal degree. This follows by restriction to the projective normal bundle with \(E|_E=\mathcal O(-1)\), see also [Lemma 2.13 on threefold blowups](https://www.maths.ed.ac.uk/sites/default/files/atoms/files/birational_geometry_of_fano_fibrations_2017.pdf#page=22). Thus
\[
 \begin{split}
   E_i^2D'&=-q h_i+\sum_p k_p n_{pi}
                                   +m_i\big(b_i-2\sum_p n_{pi}\big),\\
   E_iP_pD'&=m_i n_{pi},\qquad P_p^2D'=-k_p .
 \end{split}
\]
Different curve exceptionals have zero product. Distinct pulled point exceptionals are orthogonal on \(D'\) by the point blowup formula at the later point. The point squares are unchanged by the subsequent curve blowups, by projection. Consequently
\[
  B^2D'=\sum_i\left(-\frac{q h_i}{m_i^2}+\frac{b_i}{m_i}\right)
       +\sum_p\left(\sum_i\frac{(k_p-2m_i)n_{pi}}{m_i^2}
                                  +\frac{n_p^2}{k_p}\right).          \tag{5}
\]
Each parenthesis in the last sum equals
\[
            \sum_i\frac{n_{pi}(k_p-m_i)^2}{k_p m_i^2}
                                   +\frac{n_p(n_p-1)}{k_p}\ \ge\ 0 .
\]
This is why just subtracting the canonical cost of resolving the curve would give an inadequate bound. Equations (2), (4) and (5) give \(v_A\ge-\gamma(S)\).

## Equality on the section would force equality on the fourfold

At equality all \(m_i=1,\ b_i=0\). Each surface component is a quotient fiber section. A general curve section of each is smooth, and no two can meet on \(T\), since then a point with \(n_p\ge2\) would occur in (5). The components in \(X\) therefore meet at most at points. In particular on a neighborhood of \(T\) they are disjoint smooth centers. The multiplicity one condition implies \(Y\) is smooth at each of their generic points.

Take a projective resolution \(f:\widetilde Y\to Y\hookrightarrow X\) factoring through the strict transform of \(Y\) in the blowup of \(X\) in \(S\). Let \(E\) be the pullback of the effective exceptional divisor of that blowup. Then \(f_*E=[S]\), by the generic multiplicities and since all other components have smaller image. With \(L=f^*H\) and \(\alpha=E-f^*A\),
\[
                          \alpha L^2=\alpha^2 L=0 .                  \tag{6}
\]
For the first identity use the defining equation of \(A\). For the second, restricting the blowup to a general \(T\) gives the blowup along its smooth curve sections, by transversality in coordinates. On the strict transform of \(D\), \(E\) restricts to (3), with no point terms. Equivalently intersect on the blowup with a general member of the pulled linear system and use projection through the resolution. The restriction of the strict transform has no additional component, since a fixed exceptional locus does not lie in a general member. Thus (4) at equality gives the second identity. Here the section can always be chosen after the fixed blowup and resolution, since all preceding conclusions about \(S\) follow from general sections.

We give the elementary threefold argument needed for (6). For a big nef pullback \(L\) from a projective morphism of a smooth threefold, a rational divisor \(\alpha\) as in (6) is numerically a combination of divisors mapping to points. First \(L\alpha J=0\) for every divisor \(J\). Indeed the form \(L\) on divisors, given by the triple product, is nonpositive on the perpendicular to \(L\) by Hodge index and approximation by ample classes, with \(L^3>0\). A null vector there is in the radical. Next write \(L\) numerically as an ample rational class \(P\) plus an effective rational divisor \(\sum a_j F_j\) by bigness. The form \(P\) is negative definite on \(L\)'s perpendicular for that form, since \(PL^2>0\). Subtract a linear combination of the \(F_j\) mapping to points so that the new \(\beta\) has \(\beta P F_j=0\) on those components. This is ordinary orthogonal projection in the negative definite space, as each such \(F_j\) is perpendicular to \(L\). All the identities \(L\beta J=0\) are preserved.

For each component mapping to a point, \(\beta^2 F_j\le0\) by Hodge index on a resolution using \(P\). For every other component use \(L\), which restricts there to a numerically nonzero nef class. Its perpendicular is also nonpositive, even for a class of square zero. Hence
\[
                     0=L\beta^2=P\beta^2+\sum a_j F_j\beta^2
\]
forces \(P\beta^2=0\), whence \(\beta=0\) numerically by the negative definiteness. This proves the assertion. All uses of the divisor Hodge index form on the smooth threefold can be obtained by restriction to a smooth ample surface and weak Lefschetz.

Push forward. Divisors contracted to points give zero, so \([S]=qHA\) numerically on \(X\). Equivalently use that numerical triviality of a divisor on the smooth projective resolution gives vanishing of its rational first class by the same index theorem. This is impossible. The square of \(qHA\) has negative degree by equality in (1). The class of each fiber section is the restriction of a positive multiple of a product of two nef divisor classes from the quotient, obtained using a polarization of the abelian surface. Thus the square of their sum is nonnegative. This proves strictness.

## The modification

It remains to apply this inequality to the only outstanding case (7) of [the bounded surface criterion](SURFACE_DEFECT.md). By [the lift off points](PUNCTURED.md), write \(R_0=R_1\cup R_2\), with \(H[R_1]=\gamma_1 H^3\) and \(R_2\subset Y\). Put \(A=0\) when \(R_2\) is empty and otherwise use (1) with \(S=R_2\). We obtain
\[
       W=-A-\frac{\gamma_1}{q}H,\quad
       2\langle H\operatorname{ch}_3(\mathcal O_{R_0})\rangle
       =q(v_A+\gamma_2)+q\gamma_1+
                             \frac{2\gamma_1\gamma_2+\gamma_1^2}{q}.
\]
The right side is strictly positive for any nonempty \(R_0\), whether or not one of the pieces is empty. The left side is nonpositive by [the reduced surface bound](REDUCED_SURFACES.md). Thus the last alternative is impossible. The other branches of the bounded surface proof recover the exact integral class as stated there.

[Check 184](receipts/184_blowup.json) tests point and curve contributions with unequal orders, the projection in the threefold argument and the final identity. This proof uses integrality in the Hodge index step on the strict transform of the divisor and in the arc partition. It does not replace an arbitrary reducible divisor by a smoothing through the same surface.
