# A sharp monad with opposite line twists

On each thickened branch union take the [rank-two presentation](OPEN_TWO.md) and write \(A_0=4ae\) in principal polarization units, \(H=e\theta\). We can attain equality in [the two-loss inequality](OPPOSITE.md) at rank two, including its \(D(B)\) term. In particular the leading constant \(\sqrt{2}\) is sharp even with the prescribed nonzero \(bZ\) on the open fourfold. This example also shows why simply reducing the slope compared with the largest twist need not help with the original order dependence.

Use the surface \(S\) of that presentation, with central class \(A_0^2\theta^2-bZ|_X\). Take an arbitrarily large odd integer \(r\) and put
\[
               p=(r^2-A_0^2+1)/2,\qquad q=p-1 .
\]
These are integral since \(A_0\) is even. We use \(p\gg r>A_0\) by choosing \(r\) large enough for the fixed presentation. Write \(L_j=\Theta^j\).

## The new middle term

Keep the resolution of the surface ideal from [the row calculation](ROW_RESCUE.md), and twist it by \(L_{-r}\). Append a general row into \(L_r\) to obtain a presentation
\[
      0\to T_r\to E_r\to D_r\to0,\qquad
      0\to L_r\to D_r\to I_S L_{-r}\to0.
\]
Explicitly \(T_r=L_{-r-6ae}^{\oplus3}\oplus L_{-r-7ae}\) and \(E_r=(V\otimes L_{-r-5ae})\oplus L_r\). The extra row has arbitrarily positive entries. As in the initial construction, the rank drops by one along a relative curve on \(S\), and \(D_r\) has trivial determinant and is a bundle off that curve. The two slopes are \(r,-r\). Put
\[
             B=D_r\oplus L_q\oplus L_{-q},\qquad
             \operatorname{ch}_2(B)=(r^2-A_0^2+q^2)\theta^2+bZ|_X .
\]
The scalar coefficient is exactly \(p^2\). The slope list is \(q,r,-r,-q\), hence \(D(B)=A_0^2+\delta\), including on the geometric generic fiber used in the bound. The degrees of the surface and of the line quotients are constant in the family.

## An alternating product on the whole family

On the bundle locus take a column \(L_{-p}\to B\) with entries
\[
        v\in D_r\otimes L_p,\qquad w\in L_{2p-1},\qquad s\in L_1 .
\]
These entries denote global sections. Use any relative section \(s\) nonzero on the central fourfold. The theta section on the abelian family lifts by vanishing of higher polar cohomology. Its central divisor is a sum of coordinate divisors. The smooth connected ample intersection is not contained in any of these since each elliptic projection is nonconstant by weak Lefschetz. Choose \(w\) and a lift of \(v\) in \(E_r\otimes L_p\) generally, possible by relative generation for large \(p-r\).

Use the row \(B\to L_p\) given by
\[
                 (u,y,z)\longmapsto v\wedge u + s y-w z .
\]
The column followed by the row is zero. This works even as a complex of bundles on the whole base, by using \(E_r\) in place of \(D_r\) and adding the old columns from \(T_r\) in the source. The wedge can be written as the determinant of the old columns followed by the lifted \(v\) and \(u\). Thus each product in the old columns and the repeated-column term are zero by alternation over the base ring. The remaining two terms are \(sw-ws\).

Off the old singular curve the pairing is perfect. The new row and column have full rank except where the column vanishes. On the central divisor \(s=0\) off the curve, the two entries of \(v\) and \(w\) impose three independent linear conditions at a point. A general choice therefore gives at most a finite further failure set there. Remove both failures. The relative closed set excluded has fibers of dimension at most one by properness, and the end maps have the required ranks on the open. This gives a rank-two bundle \(F\) with trivial determinant and central second character exactly \(bZ|_X\).

## The maximal slope

Compute on the center, first off all of \(S\) and then in codimension one. In \(B\) the positive pair \(L_r\oplus L_q\) maps to \(L_p\) by the projected section \(v_-\) of \(I_S L_{p-r}\), up to sign, and \(s\). They have no common divisorial zero by the general choice of \(v\) on each component of \(s=0\). Their kernel is a line of degree \(r+q-p=r-1\). It maps injectively to \(F\) since the column projects nontrivially to the negative pair. The quotient embeds into
\[
            (L_{-r}\oplus L_{-q})/(v_-,s)L_{-p}
\]
away from \(S\). Indeed whenever a projected vector is in the column one can subtract that column and obtain a positive-pair representative. The displayed quotient is torsion free since the entries have no common factor. Equivalently one can remove their joint zeros as well and use two line quotients off codimension two. The opposite degree is \(1-r\). Hence the maximal slope on the center is exactly
\[
                 M=r-1,\qquad M^2+\delta-D(B)=2(p-M-1).
\]
Neither end can split since \(p\) strictly exceeds the top slope of both \(B\) and \(B^\vee\). We have \(M^2/(2p)\to1\) as \(r\to\infty\) at fixed order, or with \(A_0/r\to0\) over increasing orders. This family still has \(M\ge A_0\). The slope defect contributed by the old surface is visible in the equality.

[Check 268](receipts/268_sharp_opposite.json) tests the line exponents, cancellation, exact slope identity, product on the presentation and ranks, including a wrong sign and a wrong exponent.
