# The fourth character forces a linear slope bound

Here is a test on the central fourfold for rank-five bundles with the **full** character \(5+bZ\). The ranks in the monad may grow without limit. The nonzero twists need no spacing from one another. They can be different on the two ends, and either sign can occur at either end. In this note, work in units of \(\Theta\).

Consider \(A\to B\to C\) with zero product and exact ends, of bundles on the whole fourfold. Write \(V\) for the cohomology. Let \(y\) list the levels in \(A,C\), with rank multiplicities. They are sums of polar lines with any flat twists. Allow \(y=0\) entries. Let \(P>0\) be the least nonzero absolute level among them. On the middle term assume a direct sum or a filtration by subbundles, in decreasing order of the numbers \(u_i\), with graded bundles of characters
\[
                   (r_i+b_i Z)e^{u_i\theta},\qquad
                           \sum_i b_i u_i^2\ge0 .                      \tag{1}
\]
Use each level \(u_i\) with multiplicity \(r_i\) in the list \(u\). The \(u_i\) may be rational. The condition includes arbitrary twists of rank-five outputs of the [integral construction](INTERLEAVE.md), duals, polar lines and repetitions, with nonnegative primitive coefficients. One need not assume semistability or a bound on the internal slopes. The full formulas through degree four, or the numerical implications below, are important.

If the two lists fail to match at any nonzero level, or if the last sum in (1) is strictly positive,
\[
      \boxed{\quad \max\{\mu_{\max}(V),-\mu_{\min}(V)\}>P,\qquad
                              \mu_{\max}(V)>P/4 .\quad}                 \tag{2}
\]
When this maximum is **at most** \(P\), all nonzero levels match in rank and the signed primitive sum in (1) vanishes. When the maximum is **strictly less**, exactness follows. Thus for a nonmatching numerical list (2) holds as printed. For a matching list with an actual failure of exactness, use non-strict lower bounds in (2).

In particular, if there are no flat end levels and the middle is a direct sum, a result of maximal slope \(<P/4\) is already the sum of the zero-level middle blocks at the center. If at both ends the outer lines have opposite signs with positive twists confined to \(C\), the positive levels split off by isomorphisms to their targets, and the negative levels by isomorphisms from their sources. Thus a nonsplit monad in this class costs at least \(P/4\) even at full rank five. This improves the order of growth from [the general two-end test](OPPOSITE.md) under (1). It uses no count of how many polar lines were added.

## A convex function of the twists

The rank and first character give \(|u|-|y|=5\) in list lengths and \(\sum u=\sum y\). The second character, using [independence of \(Z,\theta^2\)](SLICE.md), gives
\[
              \sum b_i=b,\qquad \sum u^2=\sum y^2 .
\]
The top character uses \(\int_X Z\theta^2/\int_X\theta^4=-8/5\). It says
\[
                    \sum u^4-\sum y^4=\frac{96}{5}\sum_i b_i u_i^2 .
                                                                         \tag{3}
\]
In particular the left side is nonnegative. These numerical tests suffice, with the last replaced by \(\sum u^4\ge\sum y^4\).

Write \(v\) for the five slopes of \(V\). By [the two exact rows](TAILS.md), the concatenation of \(v,y\) majorizes the slope list of \(B\). The latter majorizes \(u\) by taking the given subbundles at the ends of the levels and using concavity of the slope polygon. Use the convex function
\[
              \phi(t)=(t^4-P^2 t^2)_+ .
\]
It is zero inside \([-P,P]\), strictly convex outside, and its derivative jumps upward at the endpoints. If the slopes of \(V\) lie in the closed interval,
\[
 \sum (u^4-P^2u^2)
       \ \le\ \sum\phi(u)
       \ \le\ \sum\phi(y)+\sum\phi(v)
       \ =\ \sum(y^4-P^2 y^2).                                         \tag{4}
\]
Hence all inequalities are equalities. No middle level can lie strictly between zero and \(P\) in absolute value. On either open ray beyond the endpoints the lists \(u,y\) agree. For example integrate the two nonnegative differences of the tails against \(\phi''\) there. They must vanish identically by continuity, and their slope jumps give the multiplicities. The equal second moments now fix the total count at \(\pm P\), and the first moments separate its signs. This also proves the strictly stronger bound in (2) for any failure of the numerical matching. In rank five \(-\mu_{\min}\le4\mu_{\max}\) by degree zero.

## Exactness of the matched parts

Now assume both extreme slopes of \(V\) are strictly inside. For every \(t>\mu_{\max}(V)\) with \(t>0\), the upper tail of \(B\) at \(t\) equals that of \(u\). The lower tails have the dual assertion. Indeed \(u\) and \(y\) agree off zero and the two majorizations coincide for these tails. It follows that all nonzero graded levels of \(B\) are semistable of their stated slopes, and the zero level has slopes in the same closed range as \(V\). For instance, if a subobject at a positive level \(j\) had slope above \(j\), lift it to the filtration term and include all higher terms. At threshold \(j\) this would beat the upper tail bound. The dual argument handles negative levels. The same proof at the bounds of the central range gives the claim at zero.

At a highest positive level \(j\), the corresponding parts \(A',B',C'\) form a subcomplex by these slope bounds. The inclusion \(A'\to B'\) is a subbundle inclusion, and \(B'/A'\) is semistable of slope \(j\) and the rank of \(C'\). If the map to \(C'\) has a positive-rank kernel, that kernel is semistable of slope \(j\). Indeed its image has slope at most \(j\), forcing equality for the kernel by semistability of the source. The kernel maps into an extension of \(V\) by \(A/A'\) inside \(B/A'\), which has maximal slope strictly below \(j\). This is impossible. The determinant of the full rank map has degree zero and hence no zero, proving exactness at this level. Take the quotient and continue, then use the dual argument at negative levels. The quotient complexes are again monads since the removed parts are exact complexes of bundles. In a direct sum the remaining middle term is exactly the zero-level summand.

The estimate is central. It does not assume a lift of any splitting or any block decomposition. When the displayed filtrations and preservation by the maps hold on the whole base, exactness of a graded complex on the center gives exactness on the base by the minors and properness. When only the numerical sign is dropped there is no deduction of (4) as an equality. The next [quantitative version](OUTSIDE_COST.md) measures this loss.

[Check 269](receipts/269_outside_gap.json) tests the moments, the convex inequality, the endpoints, a signed counterexample to the numerical step and the difference between matching and exactness.

For the signed numerical control, take five copies of each level \(-12,-5,0,5,12\) in \(u\), five copies of each of \(-13,13\) and ten zeros in \(y\). Take \(v=(-10,-10,0,10,10)\). Put primitive coefficients \(-75,151,-75\) on the three rank-five blocks at \(-5,0,5\) respectively. The signed coefficient at zero after adding is one. Both odd corrections vanish and the fourth loss of 72000 has exactly the prescribed value. The slope lists pass majorization. These are numerical data only.

At the slope endpoint there is even a bundle example with zero primitive part. Map \(L_P\oplus\mathcal O^5\to L_P\) by zero on the first term and five generating sections on the second for large \(P\), with no incoming term. The kernel is \(L_P\) plus a subsheaf of the trivial bundle of degree \(-P\). Its slopes lie in \([-P,P]\), and the nonzero levels match without exactness there.
