# Two filtrations for a divisor modification

A rank-two divisor change as in [the character calculation](DIVISOR.md) imposes conditions on every separated part of a presentation, even when the endpoints in [the section test](DIVISOR_TEST.md) match. There is also a way to recover a smaller monad for the proposed bounded result. It applies after duality to rank three if one presents the dual of the input.

## The same bundle in two ways

Keep \(N,P,Q\) of (1) and (4) of the divisor calculation. Put
\[
       F^*=F^\vee\otimes N^{-1}\otimes P^{-1},\qquad
       U=V^\vee\otimes P^{-1}.
\]
This star is an involution, with \(U^*=V\otimes N^{-1}\). The two surjections onto \(i_*Q\) are now \(E\to i_*Q\) with kernel \(U^*\), and \(U\to i_*Q\) with kernel \(E^*\). Their fiber product \(B\) is a bundle, since it fits into the two exact sequences
\[
                 0\to U^*\to B\to U\to0,\qquad
                 0\to E^*\to B\to E\to0 .
\]
Suppose \(E\) comes from \(0\to T\to G\to E\to0\). Pull back the second sequence along \(G\to E\), giving \(J\). Then push out along \(E^*\to G^*\), giving \(J'\). The resulting inclusions give two filtrations of \(J'\) whose successive quotients are
\[
                   (G^*,G),\qquad (T,U^*,U,T^*) .                    \tag{1}
\]
Indeed \(J/T=B,\ J/E^*=G,\ J'/J=T^*\), and \(J'/G^*=G\). In particular the rank of \(B\) is ten. The two filtrations exist without any assumption of stability or splitting.

These constructions also work over a joined base for a relative effective Cartier divisor and a bundle quotient on it. For the line \(P\), the extension from the divisor in [the central argument](DIVISOR.md) lifts compatibly. Over each small extension the obstruction and ambiguity for lifting a line with its prescribed identification on the divisor lie in \(H^2(\mathcal O_X(-Y))\) and \(H^1(\mathcal O_X(-Y))\) tensored with the small kernel. This follows from lifting transition functions and comparing their products using functions vanishing on \(Y\). Both groups vanish by duality and Kodaira vanishing. Apply [Grothendieck existence](https://stacks.math.columbia.edu/tag/087V) over the complete local base. This lifts the identification itself.

## Sorting the terms

Refine the terms in (1) by any bundle filtrations. Partition all the quotients into ordered groups. Assume that from each piece in a higher group to each piece in a lower one the central Hom and first Ext vanish. [The numerical test](CUT_LEVELS.md) gives a sufficient condition in terms of the two slope intervals and the second characters. The vanishings pass to all extensions of pieces on the two sides of any cut, and hold relatively by [the base change argument](OUTER.md).

Both filtrations can now be ordered from higher to lower, with subbundles first. To interchange two adjacent pieces in the wrong order, their extension has a lower subbundle and a higher quotient. The first Ext vanishing splits it. Use the preimage of the higher summand to interchange the steps. At a cut the resulting high subbundle is independent of the filtration. Indeed its composition to the low quotient from any other sorted filtration vanishes by the Hom condition. This gives inclusion in both directions. Sorting also preserves the order among the pieces of any one group. Equivalently keep each original exact sequence filtered by intersecting with the high subbundles and projecting to the quotients. An exchange of two adjacent pieces across a cut preserves exactness since their extension splits.

Write \(G_i,(G^*)_i\) for the resulting parts of the two bundles in a group \(i\), and likewise for the other terms. Then for \(D_i=\operatorname{gr}_i J'\) there is an exact sequence and a monad
\[
 \begin{split}
    &0\to (G^*)_i\to D_i\to G_i\to0,\\
    &T_i\longrightarrow D_i\longrightarrow (T^*)_i .
 \end{split}                                                         \tag{2}
\]
The product vanishes since both maps come from the second filtration. Its middle cohomology has subbundle \((U^*)_i\) and quotient \(U_i\). Thus every group disjoint from \(U^*,U\) gives an exact complex. If a group contains \(U\) and misses \(U^*\), (2) is already a monad for \(U\) on that base. The construction did not choose any of its maps just from their ranks.

For example, suppose there is just one group about degree zero containing \(U\), the other about degree \(-m\) containing \(U^*\), with \(m=2u\) in units of \(\Theta\). Allow further groups missing both. If the group at zero contains only polar terms from \(T,G,T^*,G^*\), then \(U\) has purely polar character by (2). This is impossible for \(b\ne0\), by the nonzero primitive component of \(Z|_X\). If there are **no** terms from \(G^*,T^*\) at zero then the required smaller presentation is just \(0\to T_0\to G_0\to U\to0\). In either case a separated modification cannot import a missing primitive contribution from other degrees.

## The reflected ranks

For a numerical example let each level \(j\) in \(T,G\) group with the reflected level \(-m-j\) from the untwisted list before star. Assume all the vanishings between groups, and place \(U,U^*\) at \(0,-m\) respectively. Write \(f_j=\operatorname{rk}G_j-\operatorname{rk}T_j\). Then
\[
                 f_j+f_{-m-j}=5[\,j=0\,]+5[\,j=-m\,] .                \tag{3}
\]
The same formula in \(K_0\) uses the actual star on the reflected bundles. With more general groups one sums the corresponding terms of (2). For a bounded sequence the pieces \(U,U^*\) have uniformly bounded untwisted slopes and second characters. For the other pieces their actual separation must still be checked.

This test can pass even for long nonzero lists. Take an even integer \(s\ge2\), \(m=31s-2\), and use coefficients of
\[
                     5+x\prod_{v=0}^4(1-x^{-2^v s}).
\]
They satisfy (3) by complementation of subsets, have all four vanishing moments and pass the running rank tests. This is only a numerical list with no primitive part. Add the coefficients of \(x^{-3}(1-x^{-1})^5\). The moments and both endpoints remain unchanged but (3) fails at interior degrees. [Check 133](receipts/133_filtrations.json) tests 19 such pairs, both flags in local frames and the exchanges of successive terms. The vanishing conditions and the construction of the bundles are proved above.
