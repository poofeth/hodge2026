# Allowing a divisor of failure in the five-section test

Keep the joined fourfolds in [the tower](TOWER.md). Use a very ample \(H\) with all its positive powers acyclic in positive degrees, for instance \(H=\Theta^e\) with \(e>12t\). Take positive integers \(r,q\), write \(u=r+q\), and let \(r\) tend to infinity. The integer \(q\) can vary without an upper bound.

Suppose there are bundles \(F\) on the joined fourfolds of exact class \(5+y_h|_X-H^{-u}\) at arbitrarily high orders. Here and below the powers in class formulas denote classes of line bundles. At the **center only**, allow an elementary modification
\[
        0\to G\to F_0\to i_*(H^{-r}P_0|_Y)\to0 ,                      \tag{1}
\]
where \(Y\) is an effective Cartier divisor with class \(qH\) and \(P_0\) is flat. Suppose \(G(k)\) has five sections spanning off codimension at least two for some fixed \(k\).

Then there are **bounded central representatives of the exact integral class \(5+y_h|_X\) over the joined schemes** at the same sufficiently high orders. Neither (1) nor the five sections need be given on the joined base. No smoothness or reducedness of \(Y\) is needed. The line quotient and the hypothesis on the sections after its removal matter.

The converse existence implication holds for any prescribed \(q\ge1\). For the version with just the specified central cohomological characters, the proof of sufficiency ends after the next section. The rest of the argument treats integral K-theory over the joined schemes, including nilpotents.

## Recovering the bounded bundle as a map

The central character of \(G\) is \(5+bZ-e^{-rH}\), since the quotient in (1) has character \(e^{-rH}-e^{-uH}\). By [the five-section proof](FIVE_SECTIONS.md) on the center there is a bounded rank-five bundle \(B_0\) of character \(5+bZ\) and a sequence
\[
                   0\to H^{-r}P\to B_0\to G\to0                      \tag{2}
\]
for a flat line \(P\). Compose the two maps to obtain \(\phi:B_0\to F_0\). The induced maps
\[
           \operatorname{Ext}^j(B_0,B_0)\to
                              \operatorname{Ext}^j(B_0,F_0)
\]
are isomorphisms for \(j=0,1\) and injective for \(j=2\). Indeed (2) gives even an isomorphism through degree two by uniform negative twist vanishing through degree three. The last term of (1) has vanishing Ext from \(B_0\) through degree two by its resolution by the two negative lines of degrees \(-r,-u\), with flat factors.

Consequently the given \(F\) carries a lift \(B\to F\) of the map. Over a small extension the obstruction to lifting \(B\) maps to zero under the last injection, by naturality and existence of \(F\). After lifting \(B\), change its lift by a first Ext class to cancel the error of lifting the morphism, using surjectivity in degree one. See [the deformation argument for maps](KERNEL_SLICE.md). Iterate and apply [Grothendieck existence](https://stacks.math.columbia.edu/tag/087V). In particular \(B\) already has bounded central maximal slope and the desired central character. This step never assumes the subbundle data in (1) deform separately.

## The correction from a rank-one sheaf

The dual map \(F^\vee\to B^\vee\) is injective on the center. It remains injective with flat cokernel over the joined base, by the fiber criterion for flatness. Denote the cokernel twisted by \(H^{-r}\) by \(M\). It has a two-term locally free resolution. Write \(D=\mathcal O_X(Y)\). Duality in (1) and (2) gives
\[
            0\to i_*(P_0^{-1}D|_Y)\to M_0\to P^{-1}\to0,\qquad
            [B]=5+y_h|_X+H^{-r}([M]^\vee-H^{-q}).                     \tag{3}
\]
The star here denotes K-theory duality on the perfect resolution. It is essential to include the sign of the divisor contribution.

Use [the classification of the deformations](SPLIT_SHEAF.md), with \(\mathcal L_0=P^{-1}\), \(R_0=PP_0^{-1}\). In the nonsplit case, or if \(R_0\ne1\), the extension itself deforms. Here the divisor and its line may move. In the split case with \(R_0=1\), the classification gives \(M=M_\lambda\) over the base \(A=S_h\). It gives a family \(M_{T_0}\) over \(A[T_0]/(I T_0)\), with \(\lambda I=0\). In all cases we may write
\[
            [M]=[\mathcal L]+[\mathcal L R\mathcal D]-[\mathcal L R]
                                                           +\delta_\lambda, \tag{4}
\]
where \(\mathcal D\) is the deformed divisor line of class \(qH\). In the first cases the last term is zero. In the split case \(\delta\) is the difference of the class of the polynomial family and the three indicated terms. This difference restricts to zero at \(T_0=0\), by the extension, and over \((A/I)[T_0]\), by the two-term presentation there.

Write \(\mathcal D=H^q P_D\). The three ordinary terms in (4), after dualizing, twisting by \(H^{-r}\) and subtracting \(H^{-u}\), give
\[
 H^{-r}[\mathcal L^{-1}](1-[R^{-1}])
       +H^{-u}([(\mathcal L R P_D)^{-1}]-1).
\]
All factors other than the two explicit polar powers are centrally flat. The [line correction](FLAT_CORRECTION.md) gives a bounded presentation of both differences. It remains to control \(H^{-r}\delta_\lambda^\vee\), which is invisible in the two restrictions of (4).

## Removing the large line before scaling

Put \(x=H^{-1}-1\) in K-theory. [The integral scaling calculation](CROSSING.md) gives
\[
             H^{-r}\delta_\lambda^\vee
               =\delta_\lambda^\vee+x\delta_{r\lambda}^\vee
                           +x^2\delta_{\binom r2\lambda}^\vee .       \tag{5}
\]
Indeed the higher terms vanish after three regular cuts. Duality preserves the two restriction identities, so we apply the calculation to \(\delta^\vee\). Large integer coefficients in (5) now occur only in the parameter, which still specializes to zero on the central fiber.

There is still a possible large twist \(q\) in the terms on the right of (4). For each of the three specializations in (5) there is a map
\[
                           \mathcal L R\mathcal D\to M_{T_0}.
\]
On the extension piece take the quotient by the divisor equation followed by inclusion of the torsion subsheaf. On the other piece take the first summand of the two-term presentation (2) of [the split calculation](SPLIT_SHEAF.md). These maps agree at the intersection, so they give the claimed map. Denote its cone by \(C_{T_0}\). It satisfies
\[
                 \delta_{T_0}=[C_{T_0}]-[\mathcal L]+[\mathcal L R].
\]
At the center its derived restriction is just \(P^{-1}\oplus P^{-1}[1]\), since the split summand on the divisor has the indicated line resolution and \(R_0=1\). In particular this complex is bounded independently of \(q\).

Here is why a bounded central complex of this form suffices. Choose a fixed large twist making the flat lines generated and acyclic in positive degrees at the center. A fixed number of sections generating the degree-zero cohomology of the twisted central complex lifts to degree-zero hypercohomology. Indeed the derived direct image has a finite free model over the local base with no positive terms after canceling units, by the fiber vanishing. Thus its degree-zero cohomology maps onto that at the center. Undo the twist. The resulting map from a fixed sum of negative lines to \(C_{T_0}\) has cone a bundle shifted by one. This can be checked on the center by the long exact sequence of cohomology sheaves, and then on the whole family by perfection, local cancellation and properness. The central bundle is an extension of a kernel of evaluation of a flat line by another flat line. These form a bounded family by the fixed twist, fixed number of sections and boundedness of extensions of bounded families. This proves boundedness of a two-term presentation of the cone. It is the removal of \(\mathcal L R\mathcal D\) before making this presentation that permits \(q\) to grow.

Equations (3) through (5) now express the desired class by bounded central terms over every sufficiently high joined level. Use [the fixed-scale rank reduction](FLAT_CORRECTION.md) to get one rank-five bundle of the exact integral class at each such level.

## Constructing the divisor of failure

Conversely suppose the bounded rank-five representatives \(B\) are given. For large \(r\) take \(H^{-r}\to B\) nowhere zero with bundle quotient \(G\). Choose a relative divisor of line \(H^q\) and equation \(s\). Choose a map \(m:H^{-u}\to B\) whose projection to \(G\) is nowhere zero on the divisor. On the central threefold this is possible by generation and rank four. All choices lift by the positive vanishings. The two columns
\[
       H^{-r}\oplus H^{-u}\ \longrightarrow\ B\oplus H^{-r},
                         \qquad
                         \begin{pmatrix}l&m\\0&s\end{pmatrix}
\]
give an everywhere injective bundle map with bundle cokernel \(F\), where \(l\) is the first chosen map. Its class is \(5+y_h|_X-H^{-u}\). It satisfies (1) with \(P_0=1\) and one fixed generating twist of \(G\), inherited from the bounded \(B\)'s. Yet for each fixed twist, all sections of \(F_0\) in that twist land in \(G\) once \(r\) is large, since the line quotient on the divisor has no sections there. Thus generation really does fail along the whole divisor, even with \(q\) fixed. The example with \(B=\mathcal O^5\) is unconditional at zero primitive coefficient. It does not produce the required nonzero coefficient.

[Check 150](receipts/150_divisor_lift.json) tests the dual signs, the cancellation of the \(q\)-dependent line, the local rank of the two columns and the vanishing ranges. [Check 148](receipts/148_crossing.json) and [check 149](receipts/149_split.json) concern the two further arguments needed for integral correction.
