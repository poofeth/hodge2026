# Unequal Koszul scales force a large output slope at ranks through 17

Take the monad in [the two-scale construction](TWO_SCALES.md). We use slope units in which \(H\) has degree one. Write \(a,c>0\) for the two twist scales. The two input bundles have the same rank \(s\) and degree zero. Assume
\[
               s\le17,\qquad
      \mu_{\min}(D_+(a))\ge0,\quad \mu_{\min}(D_-(c))\ge0 .
\]
For instance both first twists can be generated at the general point. This applies at the two ranks of [the bundle construction](INTERLEAVE.md) if one uses that bundle and a trivial bundle as the input pair and chooses such twists. We use the first-twist hypothesis on the central fiber only.

**If \(a\ne c\), then \(\mu_{\max}(V)>\max(a,c)\).** The maps are arbitrary subject to the monad conditions. The proof does not use the primitive coefficient. At \(a=c\), nonzero primitive coefficient is important. The independent [cohomology bound](COHOMOLOGY_WINDOW.md) handles that case at all ranks. Thus for the stated slope and rank conditions there is no bounded output along any sequence with unbounded scales tending to infinity, even if the difference is always one.

This removes the exceptional ratios in [the integral calculation](TWO_SCALES.md) under extra hypotheses. No restriction to rational ratios is needed in the slope argument. It is a finite proof with integer certificates. The numerical search for weights is unnecessary to check it.

## The slope lists and their two largest possible ranges

Divide all slopes by \(c\). Put \(r=a/c\), and list the slopes of the two first twists after division by \(c\), in decreasing order and with rank multiplicities, as \(x_i,y_i\). They are nonnegative, of respective means \(r,1\). Define
\[
 d=(5,-10,10,-5,1),\qquad K_g(z,t)=\sum_{j=0}^4d_j(z+jg-t)_+ .
\]
Suppose the claimed strict inequality fails. By [the subsheaf bound](TAILS.md), at every \(t\ge\max(1,r)\),
\[
                     \sum_i K_r(x_i,t)\le\sum_i K_1(y_i,t).           \tag{1}
\]
The sign is fixed by putting the positive summands of \(P(T^a)D_+-P(T^c)D_-\) in the middle term. The repeated common summands cancel. All auxiliary flat terms have zero positive tails.

Necessarily \(x_1+4r\le y_1+4\), by moving the threshold just below the higher endpoint if the opposite inequality holds. The higher endpoint would be at least \(5r\) and strictly above \(y_1+4\ge5\). In particular \(r\le(y_1+4)/5\). We prove
\[
             r<1\ \Longrightarrow\ y_1<19/2,\qquad
             r>1\ \Longrightarrow\ y_1<7.                              \tag{2}
\]

Measure distances backwards from \(y_1+4\) by writing \(t=y_1+4-u\). Let
\[
    \eta_i=y_1-y_i,\qquad \xi_i=y_1+4-x_i-4r,\qquad
    Y(u)=\sum(u-\eta_i)_+,\qquad X(u)=\sum(u-\xi_i)_+ .
\]
Both lists of distances are nonnegative and increasing in the weak sense. An absent distance is infinite. In these variables (1) says
\[
    Y(u)-5Y(u-1)+10Y(u-2)-10Y(u-3)+5Y(u-4)
     \ \ge\ X(u)-5X(u-r)+10X(u-2r)-10X(u-3r)+5X(u-4r).                \tag{3}
\]
All our uses for \(0\le u\le3\) satisfy the threshold condition by the bound on \(r\). A single atom at distance zero and scale one contributes the linear spline \(\phi\) with values
\[
           0,\ 1,\ -3,\ 3,\ -1,\ 0\quad\text{at }0,1,2,3,4,5 .
\]
It vanishes on the left, and has slope one after 5. The contribution at scale \(r\) and distance \(\xi_i\) is \(r\phi((u-\xi_i)/r)\). Its minimum is \(-3r\), and a negative value requires \(u-\xi_i>5r/4\).

For \(r<1\), suppose \(y_1\ge19/2\). Then \(y_2\le17-y_1\) if present, so \(\eta_2\ge2\). At \(u=2\) the left side is exactly \(-3\). At least two terms on the right must be negative, because one contributes at least \(-3r>-3\). Each requires
\[
                  x_i>y_1+2-11r/4\ge19/2-3/4 .
\]
Two such entries cost more than \(17\), whereas the sum is \(sr\le17\).

For \(r>1\), suppose \(y_1\ge7\). Then \(y_3\le(17-y_1)/2\le5\), so \(\eta_3\ge2\). At \(u=2\) the left side is at most \(-2\). Thus \(\xi_1<2-5r/4\). At \(u_0=\xi_1+r\), between 1 and 2, the first atom on the right contributes \(r\) and the others are nonnegative. Consequently
\[
                    r\le5-4u_0+(u_0-\eta_2)_+ .
\]
It follows that \(\eta_2\le5-3u_0-r<1\). Hence \(y_2>6\) and \(y_3<4\) if present, giving \(\eta_3>3\).

Set \(g=Y-X\), and write \(g_i=g(i)\). Then \(g\ge0\) through 1 by (3). The function \(g\) is concave on \([\eta_2,3]\), because \(Y\) is linear there. Define
\[
      d'=X(1)-X(2-r)>0,\quad e'=X(2)-X(3-r),\quad f'=X(1)-X(3-2r).
\]
The strict sign follows from \(\xi_1<1\). Convexity and monotonicity give \(e'\ge d'\) and \(0\le f'\le2d'\). At 2 and 3, (3) gives
\[
    g_2\ge5g_1+5d'>0,\qquad
    g_3\ge5g_2-10g_1+5e'-10f'\ge2g_2 .
\]
Concavity from \(\eta_2<1\), with \(g(\eta_2)\ge0\), gives \(g_3\le(3-\eta_2)g_2/(2-\eta_2)<2g_2\), the contradiction. This proves (2).

## A finite certificate over the entire remaining region

Choose a rectangle of ratios and possible maxima \(L\le y_1\le U\) in the table. On each rectangle choose nonnegative weights \(w_t\) supported at \(t\ge\max(1,r)\). Put
\[
 \begin{split}
 \Psi_g(z)&=\sum_t w_t K_g(z,t),\\
 I&=\min_{0\le x\le U+4-4r}\left(\Psi_r(x)-m(x-r)\right),\\
 J&=\max_{0\le y\le U}\left(\Psi_1(y)-n(y-1)+B[\,y\ge L\,]\right)
 \end{split}
\]
for two real slopes \(m,n\) and a bonus \(B\ge0\). The bonus uses a single whole rank at or above \(L\). By the means and the top comparison, (1) implies
\[
              s I\le\sum_i\Psi_r(x_i)\le\sum_i\Psi_1(y_i)\le sJ-B .
\]
Thus to contradict (1) it suffices to give
\[
                              17(I-J)+B>0 .                            \tag{4}
\]
Indeed \(s\le17\) and \(B\ge0\).

| Ratio range | Range of \(y_1\) | Threshold denominator \(N\) | Type |
| --- | --- | ---: | --- |
| \([7/6,11/5]\) | \([0,7]\) | 3 | fixed |
| \((1,7/6]\) | \([0,7]\) | 6 | moving |
| \([0,7/8]\) | \([0,5]\), \([5,6]\) separately | 5 | fixed |
| \([7/8,1)\) | same two intervals separately | 8 | moving |
| \([0,9/10]\) | \([6,7]\), \([7,8]\), \([8,19/2]\) separately | 4, 3, 3 | fixed |
| \([9/10,1)\) | \([6,7]\), \([7,8]\) separately | 10 | moving |
| \([9/10,19/20]\) | \([8,19/2]\) | 4 | fixed |
| \([19/20,1)\) | \([8,19/2]\) | 20 | moving |

The arrays in [the standalone verifier](verify_167_scale_bound.py) specify the weights. They use twice \(U\) to keep integers. For fixed thresholds, the \(i\)-th weight is at \(t=i/N\) starting with \(i=1\). The two slopes are listed and the stored bonus is \(NB\). The maximum for \(J\) is independent of \(r\). Check the endpoints, \(L\), and the knots \(y=t-j\). The upward jump at \(L\) includes its value there. For \(I\) the expression is affine in \((r,x)\) on each cell cut out by \(x+jr=t\). Check every vertex, including the sloping top \(x+4r=U+4\) and the sides of the ratio interval. The seven certificates use 5,412 such vertices. Scaling both coordinates by a common integer clears every denominator.

For moving thresholds let \(r=1\pm v/N\), \(0\le v\le1\). Entry \(i,j\), from \(i=1,j=0\), is the weight at \(i-jv/N\). The stored bonus is \(NB\) at \(v=1\) and the bonus varies linearly from zero. Both slopes equal the right derivative of \(\Psi_1\) at zero for \(v=0\). Compare the two endpoint values of every pair of moving knots, including the range boundaries and the bonus cut. No pair reverses order in either list. Thus each candidate value along a knot or endpoint is affine in \(v\) on the open interval. The upper value at a bonus cut suffices at any tied endpoint. The verifier checks (4) with equality at zero and strictly at one. The minimum of the affine differences is bounded below by the chord, giving strict positivity for \(v>0\).

[Check 167](receipts/167_scale_bound.json) tests the inequalities with integers, checks interval coverage, removes each rectangle separately and corrupts a weight in each certificate. All 26 changes fail. It also records two lists of length 1,608 at scales 1 and 2 for which (1) holds at **all** thresholds. This last test only concerns numerical slope lists, with no bundle or map asserted. It explains why a direct argument from (1) needs to keep track of rank or use additional information.

If both first twists are actually generated everywhere, bounded scales already imply bounded central inputs. Indeed their determinants range over bounded families for fixed numerical first classes, and one can embed each bundle generically and as a sheaf in \(s\) copies of its determinant by taking wedges with \(s-1\) chosen sections. Its image is generated by at most a bounded number of sections of that sum. The resulting images belong to a bounded family by stratifying the finite type parameter spaces of such maps for flat cokernels. For the normalized determinant-zero inputs this applies with the same \(H\) throughout. Hence the two-scale construction with these generated inputs cannot supply a slope bound starting from an unbounded pair. The assertion concerns this presentation, and leaves other presentations of the integral classes open.
