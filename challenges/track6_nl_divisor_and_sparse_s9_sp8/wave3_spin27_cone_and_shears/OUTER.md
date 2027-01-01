# Removing separated terms over the joined base

The [slope test](TAILS.md) leaves a possible escape when the signed ranks cancel at every nonzero level. For twists sufficiently far apart compared with the regularity of the original blocks, a bounded rank-five bundle forces **the whole complex at each nonzero level to be exact**. Removing these levels gives a monad at level zero for the very same bundle over \(S_h\). This works with nonsplit extensions inside a level and without assuming that the individual components of the map are general.

Let the three terms be sums of \(D(ja)\), where \(D\) is a bundle over the chosen fourfold family and \(j\) ranges over finitely many integers. Allow arbitrary ranks, repetitions and both signs. Take the [slope units](TAILS.md) and [function \(N(M)\)](VANISHING.md) used earlier. Suppose the rank-five cohomology \(V\) has the specified central character \(5+bZ|_X\) and maximal central slope at most \(M\). For each untwisted block **and its dual** choose a common integer \(l\ge1\) with the following properties on the central fiber.
\[
  \begin{gathered}
            H^1(D(-k))=0\quad(k\ge l),\\
         (H^{-2l})^v\longrightarrow (H^{-l})^u
                     \longrightarrow D\longrightarrow0
                   \quad\text{is exact}.
  \end{gathered}                                                       \tag{1}
\]
Here \(H\) is the fixed very ample line. A sufficiently large \(l\) exists. For the second condition use generators of \(D(l)\), with the kernel of the evaluation of \(D(l)\) generated after a further \(l\)-twist. For example take \(D(l)\) regular in the sense of Castelnuovo and Mumford, with the evaluation from all its sections. The kernel has regularity bounded by the larger of \(1\) and the regularity of \(\mathcal O_X\), by the evaluation sequence, the surjectivity on sections in nonnegative twists, and the vanishing in higher degrees. Increase \(l\) past that bound. The first condition follows from Serre vanishing and duality. One can instead use any two actual finite presentations, taking a common upper bound for the positive magnitudes of both sets of powers in (1). The estimates below use only those upper bounds.

A sufficient separation is
\[
                             a\ge N(M)+3l .                          \tag{2}
\]
This is a derived sufficient estimate. It is not an assumption imposed on all monads. If the original blocks change with \(h\), one must track their own \(l\). In particular, if \(a_h\to\infty\) and \(l_h=o(a_h)\), then either the nonzero levels can all be removed for every sufficiently high member of a bounded sequence, or there is no such bounded sequence. On a sequence with a nonexact nonzero level at each step, \(N(\mu_{\max})>a_h-3l_h\) forces \(\mu_{\max}\to\infty\).

## The vanishings

For two levels with gap \(g\ge a\), all Hom and first Ext from the higher to the lower vanish. Indeed resolve the higher block \(D(g)\) by (1). For Hom use the map from \(H^{g-l}\), and for maps from its kernel use \(H^{g-2l}\). Their slopes exceed \(l\), an upper bound for the maximal slope of the lower block by dual generation. For first Ext we also need \(H^1(D_{\rm low}(-g+l))=0\), as supplied by (1).

For a positive level and the bundle \(V\) we have the same vanishings towards \(V\). Now both powers exceed \(4M\), and \(H^1(V(-g+l))=0\) by [the effective estimate](VANISHING.md). This works also with \(V^\vee\), of maximal slope at most \(4M\). With bounded central families one may just use uniform Serre vanishing in this step in place of the explicit \(N(M)\).

These vanishings hold on the entire joined family. All relative Hom sheaves here are bundles, flat over the local base. The proper cohomology complex is perfect and commutes with derived base change. Vanishing of a degree in the residue field gives vanishing of that group over the local ring. One proof is to split off unit entries in a bounded free model over the local ring. The remaining complex has zero differential modulo the maximal ideal, so the term itself in the vanishing degree is zero by Nakayama. This argument includes the nilpotents in \(S_h\).

## The block argument

At the highest positive level use primes for the three summands \(A',B',C'\), with all lower summands denoted by subscript 0 for this step. The Hom vanishings make the high summands a subcomplex. Put \(Q=B/\alpha A\). Since \(\beta\alpha=0\), there is an exact sequence
\[
                          0\to V\to Q\to C\to0 .
\]
The inclusion \(C'\to C\) lifts to a map \(s:C'\to Q\) by \(\operatorname{Ext}^1(C',V)=0\). Lift \(s\) again to \(B/\alpha A'\) by \(\operatorname{Ext}^1(C',A_0)=0\). Since \(B/\alpha A'=(B'/\alpha A')\oplus B_0\) and \(\operatorname{Hom}(C',B_0)=0\), this gives a section into \(B'/\alpha A'\) of the induced map to \(C'\).

This section is also a left inverse. On \(B'\), the difference of the natural projection to \(Q\) and \(s\beta\) maps into \(V\), hence vanishes by \(\operatorname{Hom}(B',V)=0\). The corresponding difference in \(B/\alpha A'\) therefore maps into \(A_0\) and again vanishes by \(\operatorname{Hom}(B',A_0)=0\). This proves
\[
                          0\to A'\to B'\to C'\to0
\]
is exact. The quotient complex still has cohomology \(V\), and is again a monad of bundles. Indeed the upper map is surjective and the middle cohomology locally free, so all the required local splittings exist. Its composition is the actual zero map over \(S_h\). Iterate for every positive level. Apply the same argument to the dual monad for \(V^\vee\) to remove the negative levels.

In particular if all low entries are polar or flat, nonzero \(b\) is impossible under (2), since the low monad would have purely polar character. If low entries contain \(D_+\) and \(D_-\), they must already carry the full solution at that level. Introducing separated auxiliaries cannot rescue a failure of the low product or the low exactness. Conversely no assertion is made about the solvability of the low monad by this argument.

[Check 127](receipts/127_outer.json) tests the inequalities, the product with nonzero off-diagonal blocks, the surviving low rank, and a fault with a kernel vector from the low source entering the high middle. It does not test the geometric vanishings themselves.
