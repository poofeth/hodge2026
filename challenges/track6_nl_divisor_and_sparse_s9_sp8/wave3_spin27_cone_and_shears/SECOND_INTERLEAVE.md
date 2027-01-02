# Two exact rank-17 representatives that obstruct the rationally shifted monad

For every joined order choose any bundle \(D\) of class \(17+y_h\) on the sixteenfold by [the rank formula](INTERLEAVE.md). We construct two other rank-17 bundles \(D^+,D^-\) of that **same integral class** at this order. The choices have a consequence for all rational shifts, even with arbitrarily many additional rational polar terms.

First consider just \(D^+\). Give its small multiplication pushes arbitrary **integer** twists. Add arbitrary polar bundles that split on covers as flat translates of a common rational polar twist per block. Allow sums, ordered extensions and the signed three-term placements of [the dense-level result](DENSE_LEVELS.md). As the push errors tend uniformly to zero, the maximal slopes of any rank-five monad outputs of character \(5+bZ|_X,\ b>0\) fixed, necessarily tend to infinity. This allows the auxiliary exponents to approach the integer twists from either side at arbitrary rates. In particular it tests the 33 pushes in [the integral interpolation](SMALL_PUSH.md) with the new choice of \(D\).

There is also a choice between \(D^+,D^-\) for **arbitrary rational twists** that gives divergence under the shrinking connected-component hypothesis (1) of the dense-level result. One may decide every choice before trying any monad maps. The choice preserves each input class, including on every nilpotent in the base. These statements concern these particular representatives. An obstruction to a monad using them is not an obstruction to every monad using bundles of the same class.

## The representatives and their cohomology

Apply the rank formula in dimension sixteen a second time with inputs \(D,\mathcal O^{17}\). Call the output \(D^+\). Apply it with \(D^\vee,\mathcal O^{17}\) and dualize the result to get \(D^-\). Both have the prescribed integral class by the exact formula there. The only level-zero term before dualizing is the source \(\mathcal O^{17}\). Every occurrence of the first input is at a strictly negative exponent
\[
                              -i\alpha,\qquad 1\le i\le131071
\]
in units of \(\theta\). Here \(\alpha\) is the common sufficiently large multiple used in the rank formula. In particular take it larger than the coresolution bound \(c(D)\) of [the small push test](SMALL_PUSH.md). All other terms are polar lines. The proof constructs actual maps and locally free quotients over the joined base.

At the Gaussian center, twist \(D^+\) by any rational amount \(s\le0\) in polar units on a multiplication cover clearing the denominator. Then
\[
               H^i(D^+\{s\}\otimes P)=0,\quad 1\le i\le14               \tag{1}
\]
outside a finite set of flat parameters \(P\) on that cover. Braces indicate the rational twist after pullback. Indeed the occurrences of \(D\) have only top cohomology by the strict negative bound \(s-i\alpha<-c(D)\). Each polar line has cohomology only in degree zero or sixteen except when the exponent is zero and the flat line is trivial. This exception at any fixed twist gives at most finitely many flat parameters. The two adjacent degrees for the presentation \(0\to T\to E\to D^+\to0\) now give (1). The same proof applies after translations and further multiplication covers. By duality \(D^-\) has the corresponding vanishing in degrees 2 through 15 for \(s\ge0\). The common range includes 7, 8 and 9.

More generally the only possible exceptions to (1) for \(D^+\), apart from those finitely many flat lines, satisfy
\[
                   |s-i\alpha|\le c(D)\quad
                              \text{for some }1\le i\le131071 .         \tag{2}
\]
Indeed away from the indicated intervals each occurrence of \(D\) is either strictly positive or strictly negative for the cohomology test. The signs reverse for \(D^-\).

## Why the flat twist surface cannot occur

Use an input \([a]_*D^\pm\) with a rational polar factor of exponent \(v\), and allow flat twists. By such a polar factor we mean a bundle splitting on some multiplication cover into flat translates of that power. The signed character has the form required by the dense-level result. Specifically \([a]_*\) multiplies ranks by \(a^{32}\) and second characters by \(a^{28}\), and the polar factor has normalized character \(e^{v\theta}\). Choose one error \(\delta\) for either sign, using \(\max\{c(D^+),c(D^-)\}/a^2\).

For the integer case assume a bounded subsequence and take its component and limiting \(\lambda\) given by [the dense-level proof](DENSE_LEVELS.md). Here (1) of that proof holds automatically. Intervals about different integers separate eventually, and finitely many pure points do not lengthen any interval. Since the component has positive net primitive coefficient it contains an integer and \(\lambda\) is that integer eventually. On correcting by \(-\lambda\) the pushes in the component therefore have \(s=0\) in (1). Polar auxiliary factors, even those at neighboring rational exponents, have the same middle vanishing outside finitely many flat parameters.

In detail, on any fixed multiplication cover clearing \(\lambda\), pull back further to split the polar factors and the multiplication push. Each pushed block then becomes a sum of pullbacks of translates of \(D^\pm\), with the rational twist in its own units equal to
\[
                                s=a^2(v-\lambda).
\]
A varying flat parameter on the fixed cover still varies by a finite isogeny after this further pullback. Thus the exceptional flat parameters downstairs form a finite set. Vanishing descends by trace. The vanishing in degrees 7, 8, 9 passes to extensions, so the entire three-term corrected group has zero hypercohomology in degree 8 off a finite set. But [the Fourier calculation](FOURIER_CORE.md) requires nonzero degree 8 on a surface. This is the contradiction. The number of exceptional points may grow. Their dimension is what matters.

## A rule for rational shifts of the nonpolar inputs

For the interval \([v-\delta,v+\delta]\) choose the rational number \(z\) in it of smallest positive denominator in reduced terms. At a tie choose the closest to \(v\), then the smaller. Choose
\[
                       D^+\text{ if }v\le z,\qquad
                       D^-\text{ if }v>z .
\]
The rule uses no putative slope bound. Require the maximum component length to tend to zero. This holds for instance if the sum of the errors tends to zero. For a given finite list at an order the multiplication parameters can always be chosen large enough to impose such a bound, including by increasing the common step in the integral interpolation before its use.

If a bounded subsequence existed, use its rational \(\lambda\) from the dense-level proof. For an interval not containing \(\lambda\), the shift by \(-\lambda\) makes the block strictly positive or strictly negative including its error, giving the required vanishing in degrees 7 through 9 directly. For any interval containing \(\lambda=p/q\) in reduced terms, once the length is below \(1/q^2\) the chosen \(z\) must be \(\lambda\). Every different rational of denominator at most \(q\) is at distance at least \(1/q^2\). The sign in the rule is therefore the one giving (1) or its dual at \(s=a^2(v-\lambda)\). All corrected terms in the required component again have the middle vanishing away from finitely many parameters. The same contradiction proves divergence.

For other sign choices (2) is a necessary test for any block supplying the surface, with the appropriate reflection if dualized. A substitution between the two representatives preserves the signed class but need not preserve any monad maps. The full equation over the joined ring would still have to be solved for any alternative. [Check 199](receipts/199_second_interleave.json) tests the signed polynomial, the cohomology degrees, the scale on the common cover, and the rational rule including exact resonances of the opposite sign.
