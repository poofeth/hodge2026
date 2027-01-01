# Which degrees can survive a bounded monad

Consecutive powers of the polar line cause no exception to the [removal argument](OUTER.md). One can also deform all three terms away from the displayed direct sums. The test below uses their filtrations **only at the center**. Its constants use the two unknown bundles separately, so they may still grow with the order.

## Two arbitrary bundles

Keep \(D,\epsilon\) from [the extension test](DEFECT.md). For bundles \(P,F\) put \(g=\mu_{\min}(P)-\mu_{\max}(F)\). Then
\[
      g\ge2\epsilon,\qquad
      \epsilon(g-\epsilon)>D(P)+D(F)
         \quad\Longrightarrow\quad
            \operatorname{Hom}(P,F)=\operatorname{Ext}^1(P,F)=0.       \tag{1}
\]
The Hom assertion uses just \(g>0\). Consider a nonsplit extension \(0\to F\to W\to P\to0\). Its slope polygon lies below the polygon obtained by concatenating the two slope lists, \(P\) first. Indeed intersect a subsheaf with \(F\) and project to \(P\) as in [the slope proof](TAILS.md). Write \(r=\operatorname{rk}P\). The vertical difference of the polygons at \(r\) is at least \(\epsilon\).

* If \(r\) lies inside a linear piece of the polygon of \(W\), the middle value is the average of the two neighboring values. The upper polygon has a slope drop \(g\) at \(r\), so the difference is at least \(g/2\).
* Otherwise the rank \(r\) slope subobject has degree in \(\epsilon\mathbb Z\). If its map to \(P\) loses a rank it loses at least \(g\) in degree. If the map has full rank, equality of degrees would make it invertible outside codimension at least two. In fact the determinant has no divisor and the sheaves are bundles there. Extending the resulting section of \(\mathcal Hom(P,W)\) would split the extension.

Thus one may decrease the \(r\)-th entry of the upper list by \(\epsilon\) and increase the next entry by \(\epsilon\). This is still a descending majorizing list. Its sum of squares has decreased by \(2\epsilon(g-\epsilon)\). Apply \(D(W)\ge0\) and additivity of \(\gamma\) to get the reverse of the strict inequality in (1). This proves (1) without semistability assumptions on either input.

## Removing polar degrees

Suppose the monad on \(S_h\) has cohomology \(V\) with central character \(5+bZ|_X\) and maximal central slope at most \(M\). At the center let the terms be sums of the following bundles, or have filtrations by them in the order specified below.

* There are arbitrary given blocks \(G\), including any blocks from \(D_+,D_-\). Use each separately. For them set \(s_G=\max(\mu_{\max}(G),-\mu_{\min}(G))\).
* All remaining blocks are polar powers \(H^j\) with arbitrary flat twists. They can also be iterated extensions at the same power. Their slopes are \(j\) and their \(D\) is zero.

Define the real bound
\[
 \begin{split}
 f(s,d)&=s+\max\{2\epsilon,\epsilon+d/\epsilon\},\\
 K&=\max\left\{f\left(4M,10M^2+8b/(5e^2)\right),\
                      \max_G f(s_G,D(G))\right\}.
 \end{split}                                                          \tag{2}
\]
Omit the second entry if the given blocks are absent. In the filtration version place all polar powers \(j>K\) first, in descending order starting with the subbundle. Place those \(j<-K\) last, also in descending order. The middle may use any order of the other blocks. Direct sums always admit this ordering.

**Conclusion.** Every level with \(|j|>K\) gives an exact three-term complex on its own. They can all be removed over \(S_h\), leaving the same bundle \(V\) as the cohomology of the remaining monad. In particular the signed ranks must vanish at each such level. When the central level consists of individual flat lines tensored by \(H^j\), the signed multiplicities must even vanish separately at each flat type. The Hom between different flat types is zero, by degree and the divisor of a section.

For the proof, any two distinct polar levels in descending order have gap at least one. Their \(D\)'s vanish and \(\epsilon\le1/16\), so (1) applies. The same vanishings from a high positive level towards every middle term and towards \(V\) follow from (1) and (2). The dual gives the corresponding assertions on the negative side. Vanishings pass to extensions by the exact sequences for Hom and Ext.

Here is why the central filtration suffices. At the top positive degree in each term let \(J\) be the indicated central subbundle and \(Q\) the quotient. Then \(\operatorname{Ext}^1(J,Q)=0\) by the preceding paragraph. Across a small extension choose local lifts of this subbundle in the actual deformed term. In local frames this is the lifting of a graph of a matrix. Differences on overlaps are a cocycle in \(\mathcal Hom(J,Q)\) tensored with the small kernel. It is a coboundary, so the lifts can be glued. Also \(\operatorname{Hom}(J,Q)=0\), giving uniqueness. This gives the subbundle at every infinitesimal order of the complete local base \(S_h\). [Grothendieck existence in the projective case](https://stacks.math.columbia.edu/tag/087V) gives the corresponding map and subbundle over \(S_h\). Local freeness and exactness can be checked on the formal neighborhoods by faithful flatness of local completion at central points, then everywhere by properness.

The relative Hom vanishings make these three subbundles a subcomplex. On the central fiber apply [the two lifting steps](OUTER.md) with the high subbundles \(A',B',C'\) and the low quotients. The proof there uses only the projection
\[
                     B/\alpha A'\longrightarrow B/B'
\]
with kernel \(B'/\alpha A'\). A map from \(C'\) to this quotient \(B/B'\) vanishes, so a splitting of the middle term into two summands is unnecessary. One obtains exactness of the high subcomplex. Since the composition vanishes on the whole joined base, exactness on the center implies local split exactness of the subcomplex everywhere, by the minors and properness. Passing to the quotient monad preserves \(V\). Iterate on the remaining positive levels. Apply the dual procedure on the negative side.

This also gives a test for blocks other than polar powers. At a chosen cut it is enough that (1) hold from each upper block to every lower one and to \(V\), with an actual subbundle filtration at the cut. Exactness concerns the entire upper part in that case. No vanishing between its internal terms is needed.

## Scope of the bound

For example at \(M=1/2,b=1,e=3\) the first integer excluded by the \(V\) term alone is 131. A low block with \(s_G=0,D(G)=5\) raises it to at least 241. The absolute number of copies of that block does not affect the test. The data \(s_G,D(G)\) are separate from the fixed character of their signed difference. If a sequence needs a nonexact level \(j_h\) with \(|j_h|\to\infty\), and all the low tests stay bounded, (2) forces \(\mu_{\max}(V_h)\to\infty\). More generally the same conclusion holds if the low tests are eventually below \(|j_h|\). A uniform bound on the low tests for the actual K-theory presentations has not been proved.

[Check 130](receipts/130_cuts.json) tests 4,073 interior ranks and 4,037 ranks at breaks. It detects a planted fractional degree at a break. The check also tests 792 pairs of consecutive powers. Omitting \(D\) from (1) would even split the [Euler sequence](EULER.md) at \(u=1\), since its quotient has minimal slope at least one. That sequence has no retraction to the original line.
