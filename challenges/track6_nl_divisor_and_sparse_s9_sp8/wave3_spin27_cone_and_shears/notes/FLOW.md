# Four layers of arrows between the centered columns

Number the 21 columns of [the common inverse](COMMON.md) from zero in the order of [receipt 56](receipts/56_common.json). The fourth character passes both [fourth-character tests](FOURTH.md). Write \(z_i\) for the coefficients of \(Z^i\) in the normalized output. The value for the Gaussian columns is
\[
                \rho=11z_2/(6z_1^2)=0.7657493355916684\ldots .
\]
For the alternative scale law at \(a=1\) the value is \(55/72\). The inequalities \(11/21<\rho<1\) are strict, so the first calculation persists for sufficiently close finite corrections, as does \(11/27<\rho\).

One can join the columns by **actual degree-one arrows** with zero square that match a family of traced returns simultaneously. There are four levels and every consecutive pair of levels is joined completely. Paths with complex-rank-four endpoints have genuine cancelling products. The construction below also gives the failure when adding the internal arrows unchanged. The return identities here are per column. The equation on every vertex is stronger.

## What is being balanced

On a source spatial slope \(S\) the missing direction after the common inverse pulls back to
\[
    O(S)=I-S^2,\qquad
    (S+Q)\{Q,(S+Q)^{-1}-Q/2\}(S+Q)=O(S).
\]
Use the notation \(F(B)\) of [the norm calculation](AXIAL.md) for the two-form of a spatial symmetric matrix. For a parameter \(t\), apply the [cyclic trace](REAL.md) with first graph row \(X=S+tQ\), no compression. Its value on \(F(O)\) is given on the matrix side by
\[
       B(t)=E\left[\operatorname{adj}(X) O(S)\operatorname{adj}(X)\right].
\]
The adjugate gives the extension at a zero denominator. This is determined by the whole character. In fact the matrix products are sums of products of two minors, using \(S\operatorname{adj}(X)=\det(X)I-tQ\operatorname{adj}(X)\).

For each even corrected column the matrix is \(p(t) I\). Conjugation by each Clifford axis \(C_j\) preserves the character and sends \(Q\) to \(Q\) or \(-Q\). Changing \(S\) to \(-S\) preserves the character too. Thus \(B\) is even in \(t\) and commutes with the five axes. The only symmetric commuting matrices are scalars, as can also be checked on the 36 symmetric words. If \(H(u,v)=E\det(S+uQ+vP)^2\), then
\[
         p(t)=(1-t^2)H_{vv}(t,0)/16+t H_u(t,0)/8-H(t,0).           \tag{1}
\]
Indeed \(X^{-1}O X^{-1}=(1-t^2)X^{-2}+t\{Q,X^{-1}\}-I\).
With the determinant-square weight and \(V=X^{-1}\), the mean of \(\operatorname{tr}V^2/8\) is \(48w+\alpha\) by [the profile calculation](PROFILES.md). Multiplication by \(H\) gives \(H_{vv}/16\) there. To check the applicability when the mean is nonzero, use the second character **before** subtracting the mean. It is in the span of \(Z,h^2\) by the polynomial calculation of the common inverse. The same identities apply to the limiting Gaussian columns by continuity.

Suppose a raising arrow matrix \(f\) solves
\[
       f^2=0,\qquad \{f,f^\natural\}=F(O)
\]
in the split algebra. The following balance is also necessary if the second equation holds modulo internal commutators of each column. The trace kills those commutators. An arrow in a spatial direction \(u\) contributes a positive multiple of
\[
     (\operatorname{adj}(X)u)(\operatorname{adj}(X)u)^t
\]
at the target and the negative at the source. The adjugate applied to \(u\) is the same at both ends by the rank-one update formula. In the presence of loops or multiplicities take the trace on the designated summand spaces, with their orthogonal metrics. A loop between summands of equal slope contributes a positive semidefinite form after congruence, giving the same scalar sign. The scalar used below is the trace divided by eight. Internal arrows with both endpoints in the column cancel. Thus \(r_i p_i(t)\) must be incoming minus outgoing for nonnegative flows at every real \(t\). Here \(r_i\) is the input rank fraction.

## Why four levels

[Verifier 76](verify_76_flow.py) independently solves the common inverse equations and computes (1) by fractions. All coefficients at even powers through 14 are nonzero. They give this partition.

| Level | Columns | Number of positive coefficients, starting from degree zero |
| --- | --- | --- |
| 0 | 0, 1, 5, 12, 15, 17, 18, 20 | 0 |
| 1 | 2, 6, 11, 14 | 1 or 2 |
| 2 | 4, 9, 10, 16 | 4, 5 or 6 |
| 3 | 3, 7, 8, 13, 19 | 8 |

For the two middle rows \(p(0)>0\) and the coefficient at 14 is negative. The latter is \(1-(45+a)w\). At \(t=1\), only row 2 has changed sign relative to this leading coefficient. All these open conditions persist for corrected columns.

Consider an assignment of **whole columns** to consecutive grades with arrows raising the grade by one. The middle rows have to have both incoming and outgoing arrows. With only three grades both rows must be in the middle. At \(t=1\) the maximum supply of the bottom grade is \(1.525631765374287\ldots\), while the positive needs of the two middle rows sum to \(1.614223155057627\ldots\). These are totals with the overall input rank set to one. This excludes three grades in this assignment problem, including the finite perturbations. It does not impose a grading on unrestricted systems.

For four grades the following solution works coefficient by coefficient. At one grade write \(m_i\) for the required divergences and \(c\) for the total arriving from the preceding grade. Distribute \(c\) by giving \(\max(m_i,0)\) to each and dividing the surplus equally. Subtract \(m_i\) to get its outgoing weight. At the first and last grade use zero incoming and zero outgoing respectively. On the complete bipartite graph multiply the two endpoint allocations and divide by the total across that cut. [The fraction check](receipts/76_flow.json) verifies every one of the 168 divergences. Each of the 68 edge polynomials has every coefficient in the open interval
\[
                    (3.2\cdot10^{-10},2).
\]
These bounds give room for the next construction.

## Putting prescribed corners in actual finite columns

A finite set of rational symmetric slopes can be put inside **each** input column, before the common inverse, up to the same small change of scale on the whole list. Moreover each request can occupy its own copy of a product, and at its selected corner we can prescribe the flat part freely.

To see this, take the low and high factors approximating each Gaussian in opposite pairs. At matching indices they give a zero slope. This has the same Gaussian limit. Fix the small triple from the correction in [the common inverse proof](COMMON.md). Use its coincident version at the identity color, which has positive weight by [the color quadrature](receipts/29_cubature.json). Fix a corner of that triple. Subtract its slope from every requested slope. Each difference is a rational combination of differences \(S_i-S_j\) of corners of the low factor. Indeed the latter have rank-weighted mean zero and span all 36 dimensions by [the integral construction](INTEGRAL.md).

Insert \(m\) additional opposite pairs of that factor at scale \(1/n^2\) before color averaging. Take \(n\) divisible by the denominators of the combinations. Realize the combinations by \(n^2\) times their coefficients in copies, reversing a pair when necessary and padding by matching indices. The same \(m=O(n^2)\) works for all requests. This changes the second character by \(O(n^{-2})\) and tends to the identity in every character degree, by expanding the truncated logarithm. Insert these factors throughout the correction, then average, cancel the middle coefficient and solve for the positive column ranks as before. The two strict sign choices are made at fixed triple scale before taking the approximations. A final common rational square near one makes all inverses regular. This changes every requested slope by that same factor. All the open margins used here persist.

Work with split lines before the last inverse. Take sufficiently many copies after clearing denominators. In the product for one request make the usual independent generic translations for the internal arrows. One flat twist of the entire product gives the requested line at its selected corner. Even when the line occurs with multiplicity we can choose one unit vector in its multiplicity space. This uses distinct copies for distinct requests. It leaves the internal products and the normalized characters unchanged.

## Realizing the 68 polynomials

Use an orthonormal eigenbasis of the signed permutation \(Q\). Each vector is a signed pair divided by \(\sqrt2\), so its projector is rational. Choose diagonal slopes with entries \(Q_{ii}s_i\) in this basis. For a step changing only \(s_l\), the scalar trace polynomial up to positive scale is
\[
                            \prod_{j\ne l}(t+s_j)^2 .                \tag{2}
\]
A common denominator makes these rank-two changes into pullbacks from elliptic surfaces. Choose the flat parts by using the same spectator lines and the tensor product of the relevant surface lines at every corner in one calculation. Each changing surface has a nonzero index-one Ext class. We can set its squared norm to any prescribed positive real value. Tensor cancellations and independent-surface products may be checked on the product isogeny defined by the eight eigendirections. Its pullback on Ext is injective by trace. More explicitly one can start with the product and pull all its line bundles and arrows to the marked torus by the map of integral eigenrows. A further common multiplier clears all rational slopes. In formulas (1) and (2) use the original slope units, and rescale the arrows to the corresponding common return unit.

First reserve some weight for paths with nonzero mixed products. For every chain taking one column at each level, use a three-dimensional cube with corners assigned by subset size. There are 640 chains. Flip each of three coordinates from 2 to \(1/2\), with an independent choice of common sign for the two values in each coordinate. All other entries are zero. Use the same surface class on parallel edges of the cube. Tensor signs cancel the two routes on every square, and each route has nonzero product by the product formula. Average the eight sign choices. On each edge from level \(k\) the result of (2) is
\[
                         t^{10}(t^2+4)^{2-k}(t^2+1/4)^k.
\]
Use weight \(2^{-55}\) per edge before sign averaging. There are 3, 6 and 3 such edges at the three cuts of one cube. Subtract these polynomials from the flows. Every remaining coefficient at the limiting data is greater than \(3\cdot10^{-10}\).

Use separate sectors for the rest. Vary just one coordinate, with values \(2,3/2,1/2,0\) by level. In a given sector take one corner for every column and all 68 directed arrows. The entire square is zero, since successive products are pulled from degree two of a **nondegenerate index-one difference** on that surface. Put \(N=2^{24}\). For \(j=0,\ldots,7\) use \(j\) spectators of magnitude \(1/N\) and the other \(7-j\) of magnitude \(N\), averaging all signs. After a positive rescaling, the polynomials become
\[
                        (t^2+N^{-2})^j(1+t^2/N^2)^{7-j}.
\]
Their coefficient matrix is invertible. [Verifier 77](verify_77_steps.py) bounds each row of its inverse on the entire remaining coefficient box. The resulting 8 weights are positive on every edge, so we may choose the norms separately. The same conclusion holds after a sufficiently small common change of slope scale by continuity of the matrix inverse. Use copies averaged over permutations of the eight coordinate positions to get the full matrix \(p I\) in each column, adjusting the scalar by the trace convention. The signs of \(Q_{ii}\) do not affect (2). All these requests are finite. The actual rank of the sum is absorbed into the common scale on the squared arrow norms.

Thus there are simultaneous arrows \(f\) on the finite columns, involving coincident directions and independent directions. They have square zero and the right column returns for every \(t\). The [step receipt](receipts/77_steps.json) tests the signed averages at 15 shifts and the products on the cube. Reversing the sign on one edge breaks two squares.

## The missing mixed equation

The scalar trace and the uncontracted column trace both overlook directions inside a column. The \(f\) just constructed uses only a small set of the coefficient spaces. It has many proper invariant families. On adding the original curved internal arrows \(b_0\) there are nonzero entries of \(b_0 f+f b_0\).

Here is one precise way to force that fault. For a selected corner used as the source of a transition, include a matching pair of the low factor in the padding. Choose a vertex in the first factor with an incoming arrow whose spatial direction differs from the transition direction. Such steps exist by the slope span and connectedness. Choose the source multiplicity functional to see that incoming image. Keep this request in its own product copy as above. From the predecessor in that factor to the target in the other product the product \(f b_0\) is nonzero. Indeed the two independent surface quotients are jointly surjective, and the tensor of the two nonzero degree-one classes remains nonzero by pullback and trace. No other mixed term joins those two coefficient spaces, since the predecessor is unused and the internal arrows respect the product copies. This whole mixed product has complex-rank-four endpoints. Thus these particular arrows do not solve the curved equation with the internal systems. This is a test of the specified construction only.
