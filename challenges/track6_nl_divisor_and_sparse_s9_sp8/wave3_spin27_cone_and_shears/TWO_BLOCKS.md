# A curve of rank loss is forced by the fourth moment

The [fixed divisor proof](DIVISOR_GAP.md) can be strengthened. In that two-term setting assume the fourth moment too,
\[
                        \sum_i i^4m_i=-u^4 .
\]
Keep \(p>0\), the filtration, generic spanning and lifts of the sections to the nonnegative part. Suppose also that, for two different negative levels with the first higher, the bundle of maps from each lower source to each higher target is ample. For filtered blocks it suffices that the Hom bundle from each lower source group to each higher target group used below is ample. Assume also that the two diagonal determinant lines at the gaps below are ample. Both conditions hold for the separated, sufficiently large twists in [the interleaved construction](INTERLEAVE.md). A sufficiently high positive twist of any fixed bundle is ample.

Then the evaluating sections have rank at most **two** on a locus of dimension at least one. This excludes a line quotient on any divisor whose elementary kernel is generated off a finite set by that twist. It also rules out removing the failure merely by reordering the separated terms.

## At least two lower square blocks

Use \(v,w\) of [the moment calculation](DIVISOR_GAP.md). The measure on the real line with density \(v(-x)\) for \(x<0\) and \(w(x)\) for \(x>0\) now has the same integrals of all cubics as the length measure on \([0,u]\). This follows by integrating each step of the signed list, using the first four powers of the twists.

The positive support of \(w\) must have at least two intervals separated by a gap. Indeed its integral is positive by the earlier bound. If its only interval were \([g,L]\), ignoring endpoints, then \(w\ge1\) there by integrality. Use the cubic
\[
                               P(x)=x(x-g)(L-x).
\]
On \(x>0\) the product of \(P\) with \(w-\mathbf 1_{[0,u]}\) is nonnegative, whether or not \(L\) exceeds \(u\). On \(x<0\), \(P\) is strictly positive and \(v(-x)\) has positive mass. This contradicts equality of the integrals.

At the first gap the negative portion is square, with a generically invertible map. A second gap splits this lower square into two nonempty square parts
\[
                    \begin{pmatrix}P_1&C\\0&P_2\end{pmatrix}
                   : A_1\oplus A_2\longrightarrow B_1\oplus B_2 .
\]
For filtrations this denotes a local splitting. Both determinant divisors have positive degree, the integrals of \(w\) on the two sides of the second gap. They need to meet for the following argument. In the ordered model the terms have prescribed degrees; **for the intersection step assume their determinant lines are ample**, as when every centered determinant is trivial or flat and the twists are polar. Positive scalar degree by itself would not suffice.

## At the intersection

The two determinant divisors meet in dimension at least two. If either diagonal map loses two ranks along a curve anywhere, the full square loses at least two there by the injection on the first columns or the projection to the last rows. Otherwise take a projective integral curve inside their intersection avoiding the two finite sets of larger rank loss, and pass to its normalization. One obtains line bundles \(K_2=\ker P_2\) and \(T_1=\operatorname{coker}P_1\) on that curve. The cross map gives a section of
\[
                               K_2^\vee\otimes T_1 .
\]
It is independent of the local splittings by the kernel and quotient. This line is a quotient of the restriction of \(\mathcal Hom(A_2,B_1)\). By ampleness it has strictly positive degree. A section must vanish somewhere. At such a zero the whole square loses at least two ranks.

In fact the rank loss cannot be confined to finitely many points, since we could have taken the curve avoiding any such set. Projecting the cokernel bundle \(F\) to the lower square cokernel now gives a quotient of fiber dimension at least two on a positive-dimensional set. Every lifted upper section maps to zero there. Since \(F\) has rank four, the assertion on evaluation follows. At any point a quotient of a bundle by a line on a Cartier divisor has kernel inclusion of fiber rank at least three. Thus a kernel generated off finitely many points, as in [the arbitrary line test](ANY_LINE.md), cannot occur if the sections in the argument include the images of those generators.

For clarity, the two ampleness hypotheses in the statement and this argument concern different bundles. The first is for the lower-to-upper Hom bundle. The second is for the diagonal determinants. Both hold in the following application.

## The actual interleaved maps

For the interleaved example the generating sections of the rank-four nonnegative quotient \(G\) need not all lift to sections of its target sum. Nevertheless all the sections of \(F(k)\), for fixed \(k\) and sufficiently large prescribed scales, come from \(G(k)\) by [the negative twist argument](DIVISOR_GAP.md). They have zero projection to the full lower square. This is all that the proof of rank loss requires. The target lines alone already give generic spanning and suffice for the numerical argument.

There is a direct forced curve, whether or not the other diagonal maps have isolated rank loss. Write \(s\) for the original common rank, \(a\) for the scale and
\[
          b_j=(2(4+2s+31)+1)\big(15(2s+3)+j\big).
\]
After the first source at exponent \(-b_1+1\), the full prefix rank difference is four. Indeed it is five after the \(s-1\) extra negative lines, and this next entry has sign minus. The next four exponents in units of \(a\) are
\[
                         -b_1,\ -b_2+2,\ -b_2,\ -b_3+3
\]
with signs \(+,-,+,-\). They are two consecutive scalar diagonal blocks. The three allowed entries of that two by two triangular part vanish together in dimension at least one, by ampleness on the fourfold. Where this occurs the entire negative square loses at least two ranks. At \(s=17\) the three degrees in units of \(a\) are \(137,136,275\). For general choices their common zero set is a complete intersection curve. Even for special choices the rank bound holds.

This also excludes the [weaker condition on five sections](SMALL_DIVISOR.md) for these particular examples. Indeed a negative quotient on a polar divisor as in that criterion has no sections in any fixed twist once its negative exponent tends to infinity. Therefore the image of evaluation in \(F(k)\) must be contained in the proposed kernel \(G'(k)\). For the interleaved example the evaluation image is precisely the bundle \(G(k)\) just used. If \(G'(k)\) is generated away from codimension two, these two bundles agree there. Their inclusion is an isomorphism everywhere since its determinant has no zero divisor. This is impossible by the rank loss along the curve.

[Check 153](receipts/153_two_blocks.json) recomputes the ordered lists and checks 5,600 intervals and all 512 binary cross blocks between two simple failures. For a control take unit bins with left endpoints \(-1,2,3,4,3,4\). The first three twist moments match the interval from 0 to 6. The fourth power has error \(-144\), and there is only one positive interval of support for \(w\). The use of that fourth power is essential to this numerical argument.
