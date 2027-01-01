# Slope estimates for three-term monads

Use a smooth polarized fourfold \(X\) as in [the curve test](CURVE.md). Here we measure degree by \(c_1 H^3/H^4\), so the degree and slope of \(H^j\) are \(j\). This rescales all slopes by the same fixed factor. Suppose that on the joined family one has
\[
       A\xrightarrow{\alpha} B\xrightarrow{\beta} C,\qquad
       \beta\alpha=0,\qquad V=\ker\beta/\operatorname{im}\alpha ,
\]
with \(\beta\) surjective, \(\alpha\) an inclusion of subbundles and \(V\) a bundle of rank five and degree zero. The estimates use the central fiber. In particular they apply when the product vanishes on the whole \(S_h\). They need no genericity of the two maps. All three terms can have arbitrarily large ranks.

Here are two bounds when the powers of \(H\) are integral multiples of one scale \(a>0\) and the underlying blocks satisfy the conditions below. Write \(m_j\) for the rank at twist \(ja\) in \(B\) minus the two ranks there in \(A,C\). Assume \(m_j\ne0\) somewhere off zero.

| Signed polar moments that cancel | Necessary lower bound on \(M=\mu_{\max}(V)\) |
| --- | ---: |
| First and second | \(3a/8\) |
| First through fourth | \(3a/4\) |

The second bound is sharp for the slope inequalities alone. A [stronger test using the maps](MONAD.md) rules out its numerical extremizer for polar terms with general low blocks as specified there. An actual bounded sequence with \(a\to\infty\) in this model needs full cancellation of the signed ranks at every nonzero twist.

## The general test

For any torsion-free sheaf \(D\), list its Harder-Narasimhan slopes with rank multiplicities as \(\lambda_i(D)\). Define
\[
        H_D^+(t)=\sum_i(\lambda_i-t)_+,\qquad
        H_D^-(t)=\sum_i(-\lambda_i-t)_+,\quad t\ge0 .
\]
For the first, one may equivalently maximize \(\deg F-t\,\mathrm{rk}(F)\) over subsheaves, including zero. Intersect any \(F\) with the slope filtration and use semistability on the graded factors. The initial part above \(t\) gives equality. For the second use quotients and the negative of their degree. Thus either function is subadditive on short exact sequences, by intersecting a subsheaf with the first term and projecting, or dually taking the image in a quotient. The two actual sequences for the monad give
\[
             H_B^\pm(t)-H_A^\pm(t)-H_C^\pm(t)\ \le\ H_V^\pm(t).
                                                                         \tag{1}
\]
The signs and order matter. A matching identity of virtual classes without the maps does not imply (1).

Because \(\deg V=0\), the vector of five slopes with maximum \(M\) is majorized by \((M,M,M,M,-4M)\). Directly take the sum of any \(k\le4\) largest entries, bounded by \(kM\), or of the smallest \(k\), bounded below by \(-(5-k)M\). Therefore
\[
                    H_V^+(t)\le4(M-t)_+,\qquad
                    H_V^-(t)\le(4M-t)_+.                              \tag{2}
\]
In particular *every* positive-degree subsheaf of \(V\) or \(V^\vee\) has degree at most \(4M\).

## One scale, with arbitrarily many terms

Write each bundle in \(A,B,C\) as a sum of blocks \(D(ja)=D\otimes H^{ja}\) with \(\deg D=0\). Assume all slopes of every untwisted \(D\) belong to \((-a/2,a/2)\). The blocks, their ranks, the number of indices, and the gaps within the integral list may vary with the level. A sum of flat lines and the two unknown bundles with determinants normalized to zero are allowed when \(a\) is large compared with their slopes. No assumption on the mass of the copies is needed. Only the sorted slope lists of the terms matter. The same calculation works if these lists are supplied by a filtration with the same ordered groups.

The moment hypotheses are \(\sum m_j j^k=0\) for the indicated \(k\)'s. They apply to the signed polar correction of [the rank-five construction](INTERLEAVE.md), after normalizing the unknown pair by determinant if necessary. In general through degree four they follow when the low blocks have the desired character, all other blocks are polar lines up to flat twists, and the whole character is fixed. For arbitrary twisted bundles they are separate hypotheses. The full character alone need not separate their polar and primitive contributions.

Introduce the signed function
\[
     f(x)=\sum_j m_j(j-x)_+-5(-x)_+
         =\sum_j m_j(x-j)_+-5x_+ ,\qquad d_i=f(i).
\]
The two expressions agree by the rank and first moment. The integers \(d_i\) have finite support, \(f\) is linear between them and
\[
                       m_i=5[\,i=0\,]+d_{i-1}-2d_i+d_{i+1}.
\]
At least one \(d_i\ne0\). Summing the last identity against the powers of \(i\) gives
\[
        \sum i^2m_i=2\sum d_i,\quad
        \sum i^3m_i=6\sum i d_i,\quad
        \sum i^4m_i=\sum(12i^2+2)d_i .                               \tag{3}
\]
Away from the intervals of internal slopes, the left side of (1) at threshold \(a|x|\) is exactly \(a f(x)\), using the positive sign for \(x\ge0\) and negative sign otherwise. In particular this holds in a neighborhood of each half-integer. There every block contributes all its centered slopes or none of them.

For the two-moment estimate, \(\sum d_i=0\). Send a positive entry to the next integer outwards, meaning \(i+1\) for \(i\ge0\), \(i-1\) for \(i<0\). These neighbors are distinct. At least one positive \(d_i\) has outward neighbor \(d_j\ge-d_i\), or the total would be negative. If \(i\ge0\), evaluate just inside the midpoint toward \(i\), where \(f>0\). By (2), \(M/a\ge i+1/2\) in the limit. If \(i<0\), move a fraction \(\delta<1/2\) of the way out, sufficiently close to the midpoint. There \(f\ge(1-2\delta)d_i\). By (2),
\[
                 4M/a\ge |i|+\delta+1-2\delta\ \ge\ 2-\delta .
\]
This proves the first bound.

For four vanishing moments, \(\sum i(i+1)d_i=0\). The weights are positive except at \(-1,0\) and increase strictly going outwards. Some \(d_i\) with positive weight is nonzero, by the vanishing sum and first moment of the \(d_i\)'s. Hence some such \(d_i\) is positive, and one has an outward neighbor with \(d_j>-d_i\). Otherwise the weighted sum is strictly negative. Now \(f\) at that midpoint is at least \(1/2\) by integrality. For \(i\ge1\), (2) gives \(M/a\ge i+1/2+1/8\). For \(i\le-2\), \(4M/a\ge |i|+1\), giving the second bound.

## How close the numerical test is

Use slope units \(a=1\). The signed list on indices \(-3,-2,-1,0,1,2\) is
\[
                  m=(1,-5,10,-5,5,-1).
\]
Its nonzero \(d_i\)'s on \(-2,-1,0,1\) are \(1,-3,3,-1\). The slope vector \((3/4,3/4,3/4,3/4,-3)\) satisfies (1) for pure blocks at their nominal slopes. It suffices to compare at break points, since the functions are piecewise linear. The zero threshold already rejects any smaller maximum. [Check 124](receipts/124_tails.json) does these comparisons, tests 2,260 signed lists through degree two and 624 through degree four, and checks a block crossing the assumed midpoint. These are tests of the necessary inequalities. The next step is to use the equation \(\beta\alpha=0\).
