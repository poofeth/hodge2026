# Measuring primitive coefficients across arbitrarily short gaps

Suppose \(P\) belongs to a bounded family of three-term perfect complexes on \(B=E_i^{16}\) and has a presentation by the shifted terms of [the moving cut proof](MOVING_CUT.md). Suppose all the error intervals lie in a fixed compact interval \([-M,M]\). For each signed input in degree \(i\), absorb the sign \((-1)^i\) in the coefficients of its character
\[
                          e^{v\theta}(r_v+\beta_v Z).                 \tag{1}
\]
Repeated exponents can be listed separately. Its error interval is \([v-\delta_v,v+\delta_v]\) and the terms satisfy the full cover tests there. Direct sums or ordered extensions on the torus suffice. The constants here depend on the bounded family and \(M\), with **no dependence on the number, sizes or spacings of the summands**.

At any cut \(x\) outside the closed intervals put
\[
                      B_j(x)=\sum_{v>x}\beta_v v^j .
\]
For every \(0\le j\le12\), these numbers are bounded and take only finitely many rational values over the whole collection. For \(0\le j\le11\), the combinations
\[
                        B_{j+1}(x)-x B_j(x)                            \tag{2}
\]
are uniformly Lipschitz across all cuts in \([-M-1,M+1]\) for each member.

Consequently if a connected component of the union shrinks to a point \(\lambda\), pass to a subsequence with constant signed moments \(b_j\) on that component. Then
\[
                           b_j=b_0\lambda^j,\qquad 0\le j\le12 .       \tag{3}
\]
If \(b_0\ne0\), the limit is in a fixed **finite set of rational numbers**. There is no hypothesis here on how many other intervals approach the same limit.

## The difference of two twists

Use the normalized cohomology dimensions \(a^i(P,q)\) at general flat twists on multiplication covers from [the real limit proof](REAL_LEVELS.md). On any compact box these have a uniform Lipschitz constant in the rational coordinates \(q\). Only the bounded family of the complexes enters that estimate. The displayed terms can have arbitrarily large cohomology.

Take \(y>M+2\) rational. Choose three axes \(I\) and put \(q_j=-x\) for \(j\in I\), \(q_j=y\) otherwise. Define
\[
                    U_I(x,y)=\sum_{i=-1}^1(-1)^i a^i(P,q).
\]
For \(v>x\) every coordinate of the shifted twist is positive including the errors. For \(v<x\) exactly three are negative. The index calculation on elliptic factors in [the same proof](REAL_LEVELS.md) puts cohomology of the first set of terms only in degree zero, and of the second only in degree three. The first set forms a subcomplex by the cut. After accounting for the three complex degrees, the quotient has cohomology starting at two. Thus \(U_I\) is the signed Euler characteristic of the **whole upper subcomplex**, normalized for the cover. Two axes would leave an overlap in degree one.

Compare \(I=\{0,1,2\}\) with \(J=\{0,2,5\}\). On a coordinate plane indexed by \(i,j\), the degree of \(Z\) is \(-6\) if the two indices are the same spin coordinate with different colors, \(-4\) if they have the same color, and \(-2\) otherwise. See [the coordinate calculation](COLLIDING_LEVELS.md). The sums on pairs inside the triple, across its two parts, and outside it are
\[
 \begin{array}{c|rrr}
          I&-12&-120&-252\\
          J&-8&-128&-248 .
 \end{array}
\]
The rank terms in Riemann-Roch agree for the two tests. For a \(\beta_v Z\) term the difference, before multiplying by \(\beta_v\), is
\[
        -4(v-x)(v+y)^{13}+8(v-x)^2(v+y)^{12}-4(v-x)^3(v+y)^{11}
                     =-4(x+y)^2(v-x)(v+y)^{11}.
\]
Indeed the two coordinate indices supplied by \(Z\) remove the corresponding two factors of the exponential. Off-diagonal matrix entries do not pair with these diagonal twists.

It follows that
\[
       \frac{U_I(x,y)-U_J(x,y)}{-4(x+y)^2}
                   =\sum_{v>x}\beta_v(v-x)(v+y)^{11}.                 \tag{4}
\]
Choose twelve fixed distinct rational values of \(y>M+2\). Inverting the fixed Vandermonde matrix gives (2) from the coefficient of \(y^{11-j}\) divided by \(\binom{11}j\). The left sides of (4) are uniformly bounded and Lipschitz in \(x\) on the cuts, so the same is true of (2). On **every** open gap the slope of (2) is \(-B_j(x)\). Comparing any two rational points within that gap bounds \(|B_j|\) by the Lipschitz constant, however short the gap. The value for \(B_{12}\) follows from (2) for \(j=11\) and the bound on \(B_{11}\). Outside the compact range it suffices to use the adjacent empty or full sum.

## Discreteness and collisions

For each signed input the Euler characteristics on products of \(d=j+2\) coordinate curves are integers. The difference between two such choices is an integer coefficient times \(\beta_v v^j\), since the ranks give equal contributions. For \(d=2,\ldots,14\), the greatest common divisors of the differences of the plane sums are alternately 2 and 4, starting with 2. These are fixed finite sets of coordinate choices, computed in [check 197](receipts/197_three_axes.json). Hence \(4B_j(x)\) is integral throughout, proving finiteness. The same proof works with signed sums of ambient inputs when (1) is only given for blocks that remain together at the cut.

Evaluate (2) on cuts immediately before and after a shrinking component, chosen so both cuts approach \(\lambda\). The two sets of \(B_j\)'s take only finitely many values. Pass to constant subsequences for both. Their difference gives the component sums \(b_j\), and the Lipschitz estimate gives \(b_{j+1}-\lambda b_j=0\). This proves (3), including the case \(b_0=0\). If \(b_0\ne0\), \(\lambda=b_1/b_0\) belongs to a fixed finite rational set. For a single isolated input with nonzero coefficient this argument bounds its actual rational exponent to that same finite set, by taking the difference of the first two moments.

[Check 197](receipts/197_three_axes.json) also recovers the twelve slopes by exact interpolation even with gaps below \(10^{-30}\). Its controls omit a part of the orientation calculation, use only eleven probes, or change an interior moment. The [next step](DENSE_LEVELS.md) applies the result with no bound on the number of groups.
