# Removing a chain of elementary modifications

On the joined fourfolds of [the tower](TOWER.md) take a fixed very ample \(H=\Theta^e,\ e>12t\). Suppose at arbitrarily high orders one has rank-four bundles of exact class \(5+y_h|_{\mathcal X}-H^{-u}\). At the center only, suppose they are obtained by (2) of [the filtration calculation](FILTRATION.md) from a bundle \(F_0\) of which one fixed twist has five sections spanning off codimension two. We require \(r_0\to\infty\). Each increment \(r_j-r_{j-1}\) can be any positive integer, including consecutive steps or arbitrarily large steps. Neither lifts of the modifications nor a three-term presentation are required.

* There are rank-five bundles over these joined levels with bounded central restrictions of character \(5+bZ|_X\). In particular this would give a single analytic family by [the boundedness criterion](CURVE.md). This implication has **no bound on the number of modifications**.
* For a bounded number of modifications there are also such bundles of the **exact integral class** \(5+y_h|_{\mathcal X}\). This is a criterion equivalent to uniform boundedness for the exact class. The converse works for any prescribed finite number of steps.

These are sufficient conditions for the construction in the question on maximal slope. At nonzero primitive coefficient they have not been achieved. For instance the example in [the two-block calculation](TWO_BLOCKS.md) has a definite failure for the single modification.

## Lifting just one side of a triangle

Let \(K\) be perfect over a projective smooth family over the complete local base here, with central triangle
\[
                        U\xrightarrow{f}K_0\to V\to U[1].
\]
If \(\operatorname{Ext}^1(U,V)=0\), then \(U\) and the map \(f\) lift over the base with target the given \(K\). In particular the lower part lifts as the cone. No vanishings from the lower part to the upper part are needed.

In fact the hypothesis gives an injection
\(\operatorname{Ext}^2(U,U)\to\operatorname{Ext}^2(U,K_0)\)
and a surjection
\(\operatorname{Ext}^1(U,U)\to\operatorname{Ext}^1(U,K_0)\).
Over a small extension, the obstruction to lifting the source maps to the pullback of that for the target, which is zero. After lifting the source, the obstruction to lifting the map belongs to the latter first Ext with the small kernel as coefficients. Changing the source lift by a first self-Ext changes this error by its composite with \(f\), up to sign. Thus the map lifts too.

For detail, the natural obstruction used here is the connecting class of the base extension triangle as in [Lieblich, Theorem 3.1.1 and sections 3.2 to 3.4](https://arxiv.org/pdf/math/0502198#page=12). Its construction uses the natural truncation and boundary for derived restriction after pushforward across the small extension. Hence it commutes with \(f\). Once lifts exist the map obstruction is just the boundary from applying derived Hom from the lifted source to the triangle of the lifted target, its reduction and the small kernel. Under adjunction this is the error of the chosen two extension triangles being compatible with \(f\). Replacing the source triangle by its translate by a first self-Ext adds the pushout of that class. This gives the stated change rule. Equivalently on resolutions the error is the coboundary of a lifted map and a change of the source differential adds its composition with the given map. Only the reductions enter those compositions since the coefficient ideal is killed by the maximal ideal. Algebraization of the complexes and maps follows as in [the restriction calculation](TRANSFORM_TWISTS.md).

## Recovering the upper part

Write \(W,N_i,L_m\) for the central pieces of [the filtration](FILTRATION.md). The top piece \(W\) is bounded. The cohomology sheaves of the lower pieces are flat lines times \(H^{-r_i}\), in degrees \(-1,0\). Ext from \(W\) to each such piece in degree one uses at most ordinary second Ext towards its lines. This vanishes uniformly for large \(r_0\), by duality and Serre vanishing for the bounded family. It passes to every extension of the lower pieces whatever their number. The lifting result therefore produces a perfect complex lifting \(W\), hence a bundle by its derived central restriction. This proves the first assertion without any assertion about its class away from the center. A possible movement of determinant can be removed with the fifth root on the formal Picard group when needed.

## Recovering the integral class

After the first step retain the lifted cone. For \(i<j\) the first Ext from \(N_i\) to \(N_j\), or to the final \(L_m[1]\), is zero. Indeed every ordinary group used has degree at most two and is towards a strictly lower power, even when the two exponents differ by one. Thus the remaining pieces lift successively, again just as triangles. Write their lifts after removing the indicated twists as \(C_i\), with signed ranks \(a_i=0\) for \(i<m\) and \(a_m=-1\) for the last piece. The last \(C_m\) specializes to a shifted flat line. Additivity gives, with \(\mathcal W\) the lifted first bundle,
\[
 \begin{split}
    5+y_h|_{\mathcal X}-H^{-u}
       &= [\mathcal W]+\sum_{i=0}^m H^{-r_i}[C_i],\\
    5+y_h|_{\mathcal X}
       &= [\mathcal W]+\sum_{i=0}^m H^{-r_i}([C_i]-a_i).               \tag{1}
 \end{split}
\]
Every correction in (1) has a bounded presentation by [the transform argument](TRANSFORM_TWISTS.md). With a bounded number of steps, their sum is still bounded. Apply [the fixed-scale rank reduction](FLAT_CORRECTION.md) to get the rank-five bundle of the exact class. This proof for one modification also gives an independent route to [the one-divisor result](SMALL_DIVISOR.md), without classifying the deformations of the torsion term. With many steps the first conclusion remains available even if the number of corrections in (1) grows.

## Constructing the chains in the converse direction

Given bounded representatives of the exact class, quotient by a general \(H^{-r_0}\) as in [the rank-four proof](RANK_FOUR.md). The result \(F_0\) has a fixed generating twist. For step \(j\) take a relative section \(s_j\) of \(H^{r_j-r_{j-1}}\), regular on the center. Form
\[
          H^{-r_j}\xrightarrow{(v_j,s_j)}
                                  F_{j-1}\oplus H^{-r_{j-1}} .
\]
Choose the first entry nowhere zero on the central divisor. This is possible by generation of \(F_{j-1}(r_j)\) and rank four on a threefold. The resulting cokernel is a bundle \(F_j\) giving the desired modification. Indeed \(F_{j-1}\) injects into the cokernel and the remaining quotient is \(H^{-r_{j-1}}|_{Y_j}\).

For the needed generation and lifting of sections, \(F_{j-1}\) admits a surjection from the original bounded bundle plus the earlier target lines, with kernel filtered by the earlier source lines. This follows by pulling back the next presentation, or one can just lift each map to that direct sum. After the twist \(r_j\), every earlier line is at a positive exponent, so is generated and acyclic in higher degrees. The bounded term has the same properties by large \(r_0\). Choose sections upstairs in that sum and project, which also establishes the next presentation. The class telescopes exactly to \(5+y_h|_{\mathcal X}-H^{-u}\). This converse does not require general position among different divisors. With the trivial starting bundle these examples are unconditional at \(b=0\).

## Other possible forms of the criterion

The lifting proof also works for a central triangle filtration of a perfect complex with pieces in a common interval of three consecutive cochain degrees, with a bounded rank-five bundle as the first piece and the lower pieces successive extensions by triangles of shifted flat factors at strictly decreasing polar levels. The first negative magnitude must tend to infinity. The needed Ext groups now use ordinary degrees at most three. For integral correction suppose the total number of flat factors is bounded, and the polar class after replacing each lower piece by its signed rank cancels the prescribed polar discrepancy. This cancellation can be tested by integral binomial coefficients through degree four, by the relative Koszul identity. Apply [the transform calculation](TRANSFORM_TWISTS.md) after shifting each piece into the indicated range. The ranks of the levels do not have to vanish separately. The same proof works for a bounded first complex with bounded cohomology bundles in the given interval, using a bounded presentation as at the end of that calculation.

[Check 157](receipts/157_multiple.json) tests the local rank conditions for 1,134 choices, the integral signs over 160 varying chains, the three-degree limit of the Ext calculation and a five-difference example of cancellation between levels. In 155 of the 160 chains even the linear flat coefficient is nonzero. Dropping the correction in (1) is unjustified.
