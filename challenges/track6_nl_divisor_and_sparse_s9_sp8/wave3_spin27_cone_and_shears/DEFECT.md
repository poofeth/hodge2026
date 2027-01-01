# A bound from the second character of an extension

On the marked fourfold the vanishing in [the restriction proof](VANISHING.md) has a much smaller sufficient threshold. This argument also allows arbitrary flat twists. It uses only the divisor lattice, the slopes and the second character. No regularity estimate or choice of flag is required.

Use \(H=e\theta\) as before. Measure slope in units of \(H\). For any bundle \(F\), write \(\lambda_i\) for its descending list of Harder-Narasimhan slopes including multiplicities. Put
\[
   \gamma(F)=\frac{\int_X \operatorname{ch}_2(F)H^2}{\int_X H^4},
    \qquad D(F)=\frac12\sum_i\lambda_i^2-\gamma(F),\qquad
                  \epsilon=\frac{1}{16e}.
\]
Then \(D(F)\ge0\). Indeed [Bogomolov's inequality for semistable torsion-free sheaves](https://annals.math.princeton.edu/wp-content/uploads/annals-v159-n1-p04.pdf#page=2) bounds the normalized second character of each slope factor of rank \(r\) by \(c_1^2 H^2/(2r H^4)\). The Hodge index theorem on a smooth complete intersection surface bounds this by \(r\mu^2/2\). Add the factors. Dualizing a bundle preserves \(D\), as does twisting by a power of \(H\).

Every nonzero effective divisor on \(X\) has normalized degree at least \(\epsilon\). Its class extends integrally to the sixteenfold by weak Lefschetz. The class \(\theta^{15}/15!\) is integral on the product of elliptic curves, by direct expansion of the product polarization. Division of the intersection number by \(t^{12}e^4 16!\) gives the stated degree unit. The restriction of a coordinate divisor attains it.

## The extension test

Let \(L\) have numerical class \(nH\) and put \(s=\mu_{\max}(F)\). If \(n\ge s+2\epsilon\) then
\[
     \operatorname{Ext}^1(L,F)\ne0
            \quad\Longrightarrow\quad
                    \epsilon(n-s-\epsilon)\le D(F).                  \tag{1}
\]
In particular the first Ext vanishes above a bound that can be calculated separately on each given low block. The same reasoning works on the sixteenfold with \(\gamma\) measured against \(H^{14}\).

To see this, take a nonsplit extension \(0\to F\to W\to L\to0\). The slope list of \(W\) is majorized by
\[
                           (n,s,\lambda_2,\ldots).
\]
This follows by the subsheaf argument of [the slope inequalities](TAILS.md), or by convex interpolation between the ranks of the slope filtration. A subsheaf of rank \(j\) projects either to zero or to rank one. In the latter case its degree is at most \(n\) plus the first \(j-1\) slopes of \(F\). The same bound in the former case follows from \(n\ge s\).

The top slope of \(W\) is at most \(n-\epsilon\). For a top factor of rank at least two this follows from the first two entries of the majorizing list. For rank one, a nonzero projection to \(L\) identifies the subsheaf with a subsheaf of \(L\). Its degree loss is the degree of an effective divisor. If the divisor is zero the inverse over the complement of codimension at least two gives a section \(L\to W\) there. It extends over \(X\) since the Hom bundle is reflexive on a smooth variety. This splits the extension. If the projection is zero the slope is at most \(s\).

It follows that the slope list is majorized by the stronger list
\[
                     (n-\epsilon,s+\epsilon,\lambda_2,\ldots).
\]
Indeed only the first partial sum changed, and this is still a descending list. Nonnegativity of \(D(W)\) now gives
\[
     n^2+2\gamma(F)=2\gamma(W)
          \le \sum_i\lambda_i(W)^2
          \le n^2+\sum_i\lambda_i(F)^2-2\epsilon(n-s-\epsilon),
\]
which proves (1). If a known top line projects with divisor of degree \(d\le(n-s)/2\), one can replace \(\epsilon\) in the last inequality by \(d\).

## Rank five

For \(V\) of central character \(5+bZ|_X\) and maximal slope at most \(M\), the majorizing list \((M,M,M,M,-4M)\) gives
\[
        D(V)=D(V^\vee)\le 10M^2+\frac{8b}{5e^2}.
\]
Thus for \(F=V,V^\vee\) and all \(P\in\operatorname{Pic}^0(X)\),
\[
  H^1(X,F\otimes P(-n))=0 \quad\text{for all integers } n\ge N_*,
  \qquad
  N_*=1+\left\lfloor
  4M+\max\left\{2\epsilon,\ \epsilon+
                  \frac{10M^2+8b/(5e^2)}{\epsilon}\right\}
       \right\rfloor.                                                 \tag{2}
\]
The gap is strict in the test for (1). For example at \(e=3,b=1,M=0\), (2) gives 9 for every \(t\). These are sample parameters for the inequality. Existence of a semistable representative at that multiplier has not been assumed. The separation proof in [the monad argument](OUTER.md) may use \(N_*\) in place of \(N(M)\).

[Check 129](receipts/129_defect.json) compares all 8,621 admissible ordered lists in its finite integer test. The improved partial sums are attained in 621 cases at the level of lists. Removing the nonsplitting condition invalidates the bound for all 621 initial lists, as the direct sums show. The check also tests the divisor degree and the strict cutoff. The slope proof allows rational lists without the size restrictions of the test.
