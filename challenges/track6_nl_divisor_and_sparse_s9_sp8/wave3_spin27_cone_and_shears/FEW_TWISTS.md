# First cohomology at a few moving twists measures the defect

Use a fixed smooth projective variety \(Y\) of dimension \(d\ge2\) with very ample \(H\), \(s=H^d\), \(K_Y\equiv\kappa H\) and slopes divided by \(s\). Take a torsion-free sheaf \(E\) of rank \(r\) and its [second-character defect](DEFECT_RETURN.md) \(D(E)\). The variety may vary in the fixed chart family. Restrict to a general complete intersection surface \(S\) cut by \(d-2\) copies of \(H\), with \(S=Y\) in dimension two. Then
\[
  \max_{j\in\mathbb Z}h^1(S,E(j)|_S)
       \ \le\ sD(E)+O(1)
       \ \le\ \sum_{i=1}^g h^1(S,E(j_i)|_S)+O(1)                       \tag{1}
\]
for an explicitly specified list of at most \(g\le r\) integers \(j_i\). The two additive constants in the chain can differ and depend only on the rank and the fixed numerical data of the geometry. In particular, bounded defect is equivalent to bounded first cohomology at these twists. This works even if the slopes and the second character are unbounded, with no condition on the first class.

## Group the slopes

Use the finite projection to projective space by sections of \(H\), chosen so \(S\) is the inverse image of a plane as in [the plane argument](PLANE_DEFECT.md). For a general flag one can take general equations as part of the projection. Equivalently fix any such projection and take the inverse images of a general flag. Put
\[
                 c=(\kappa+d+1)/2,\qquad U=rs(|c|+rs)+1 .
\]
For each slope factor of slope \(\lambda\), its pushforward restricted to a general line has degrees in
\[
                   [\lambda-c-U,\lambda-c+U]
\]
with mean \(\lambda-c\), by that argument and [its higher-dimensional version](DEFECT_RETURN.md). This is uniform in the factor. Group consecutive slopes, inserting a separator wherever a gap is greater than \(2U+2\). For each group use its largest slope \(b_i\) to set
\[
                         j_i=\lfloor c-b_i-U\rfloor-1 .
\]
There are at most \(r\) groups and each has spread at most \((r-1)(2U+2)\).

## The two estimates

For each group \(T_i\) of the slope filtration, compare the index on the plane with the sum of the line indices from its individual factors as in the proof of (2) of [the defect criterion](DEFECT_RETURN.md). This time the first degree may be nonzero, but the linear terms cancel. Explicitly for \(T\) of rank \(a\) with slopes \(\lambda_j\) one has
\[
 \begin{split}
 \tfrac12\sum_{\nu}a_\nu^2
       &=s\sum_j(\lambda_j^2/2-c\lambda_j)+O(1),\\
 \operatorname{ch}_2(\pi_*T)\,H_{\mathbb P^d}^{d-2}
       &=\operatorname{ch}_2(T)H^{d-2}
                       -s\,c\sum_j\lambda_j+O(1).
 \end{split}
\]
The \(a_\nu\) are the splitting degrees from the individual factors. In the second formula the two contributions to \(c\) are the canonical term upstairs and half the anticanonical degree downstairs. The remaining terms depend only on the fixed numerical data and the ranks, including the bounded within-factor variances. The difference of the two lines is the split plane index minus the actual plane index, the same at every twist. It is \(sD(T)+O(1)\). The upper bound of (1) follows by applying the two outer section estimates to all the factors as in [the plane calculation](PLANE_DEFECT.md), using the plane and line steps of the flag.

At \(j_i\) every line degree for \(T_i\) after twisting is between \(-2-(r-1)(2U+2)-2U\) and \(-1\). Thus the split plane index there is bounded and
\[
                     h^1(S,T_i(j_i)|_S)\ge sD(T_i)-O(1) .
\]
All later groups have no sections there. All earlier groups have no second cohomology there, since their line degrees after twisting are at least \(-2\). These conclusions use the same plane estimates, not semistability of restrictions. Apply the first assertion to the quotient by the groups through \(i\), and the second assertion to the subobject of groups before \(i\). In the exact sequences, first cohomology of the groups through \(i\) injects into that of \(E\) and surjects onto that of \(T_i\). This proves the lower bound in (1), since \(D(E)=\sum_i D(T_i)\).

The restriction of the finitely many exact sequences and the line splitting bounds hold for a general flag as in the plane argument. In a varying family all constants above remain fixed. If a test for an **individual** central bundle is known on a special smooth complete intersection, the same upper bounds at the chosen twists hold on a general one by semicontinuity for a vector bundle.

## Consequence for any polar-ended monad

Suppose the middle bundle \(B\) of a three-term monad over the joined fourfold has fixed rank and both outer terms are polar sums with flat twists, of arbitrary levels. Suppose the central output has first class zero and second character \(bZ|_X\), \(b\ne0\). Then the central first class of \(B\) is a polar multiple, and the nonpolar component of its second character is \(bZ|_X\). Apply [the endomorphism version of the defect test](DEFECT_RETURN.md). If the ordinary criterion fails, on **every** such monad at sufficiently large order \(h\),
\[
               \max_{1\le i\le g}h^1(S,B(j_i)|_S)
                                      \ge C_1\sqrt{\log h}-C_2
\]
for \(C_1>0\). The inequality applies also when the product is identically zero over the whole base and both end maps split on the center. For the rank-five output both the rank and second character are fixed. The [test with two fixed twists](TWO_TWISTS.md) is then simpler.

[Check 298](receipts/298_few_twists.json) tests the gaps, the index cancellation with arbitrary first degree and the two directions in the exact sequence.
