# The earlier limiting constant is unattainable on the whole fourfold

Use principal units on \(X\). Consider a three-term monad with outer polar lines at \(-p,p\), allowing flat twists. Assume exact ends on the **entire fourfold**, both end maps nonsplit on the center, and cohomology \(V\) of full central character \(5+bZ|_X\), with \(b>0\) fixed. Write \(M=\mu_{\max,\theta}(V)\) on the center. Assume the monad with its outer lines extends as a monad to one of the six-dimensional branches. For a fixed very ample \(H=e\theta\) put
\[
 v=\theta^4,\qquad s=e^4v,\qquad
 L=2+10^6(5s+1)^4/e .
\]
Then along any such sequence with \(p\to\infty\),
\[
     \boxed{\qquad \liminf\frac{M^2}{p}\ge
                          \frac15+\frac{1}{45L^2} .\qquad}            \tag{1}
\]
Without the branch use the right side divided by 16. The numerical improvement is tiny. Its point is that even in the limit the [second-character estimate](OPPOSITE.md) alone cannot be sharp. In contrast [rank two off a curve](SHARP_OPPOSITE.md) attains the full second-character bound. The square-root **power** in rank five is still sharp by [the opposite monads](FIVE_SHARP.md). There is no claim that (1) is the best constant.

## The two high slopes

We may suppose \(M\le\sqrt p\), by passing to the subsequence of indices with this property. Use the geometric generic fiber of the trait in [the two-end proof](OPPOSITE.md), or the center alone in the second version. Write \(B\) for the middle bundle on this fiber, and let \(\lambda=(\lambda_1,\ldots,\lambda_7)\) be its descending slope list. By that proof the list is majorized by
\[
                x=(p,M,M,M,M,-4M,-p)
\]
and \(a=p-\lambda_1,\ c=p+\lambda_7\) are both at least \(\epsilon\), where \(\epsilon=1\) on the trait and \(1/16\) on just the center. Also
\[
   \sum x_i^2-\sum\lambda_i^2
       =20M^2+2\delta-2D(B)=O(p),\qquad
          \delta=8b/5,\quad D(B)\ge0
\]
in the notation of [the plane estimate](PLANE_DEFECT.md). These numerical characters persist by flatness. Since \(\langle\lambda,x-\lambda\rangle\ge0\) by summation by parts, the squared distance between the lists is \(O(p)\). Thus the five interior slopes are \(O(\sqrt p)\), and the first and last gaps of \(\lambda\) are \(p+O(\sqrt p)\). The same scalar product is bounded above by half the difference of the squared lengths and below by
\[
             a(\lambda_1-\lambda_2)+c(\lambda_6-\lambda_7).
\]
So \(a,c=O(1)\).

## A cubic amount of middle cohomology

Apply (1) and (3) of [the plane estimate](PLANE_DEFECT.md) with the split sum \(A\) on projective space. Put \(K_X\equiv k\theta\). By the monad, \(\chi(B)\) is the sum of the fixed central index of \(V\) and the two line indices. Their cubics cancel. Hence
\[
 \begin{split}
       \chi(B)&=2v p^4/24+O(p^2),\\
       \chi(A)&=\frac v{24}
                 \left(2p^4-4(a+c)p^3\right)+O(p^2),\\
       h^2(X,B)&\ge \frac{v(a+c)}6 p^3-O(p^2).
 \end{split}                                                          \tag{2}
\]
In the second calculation the cubics of the two high slopes cancel to order \(p^2\) since \(a,c\) are bounded, and the interior fourth powers are \(O(p^2)\). This is where the full character on a complete fourfold enters.

## The upper bound from a plane

Let \(T=\lceil Lp/e\rceil\). On the center the [regularity estimate](QUADRATIC_REGULARITY.md) gives
\[
         H^2(X,V(T H))=H^1(X,V(-T H))
                          =H^2(X,V(-(T+1)H))=0                        \tag{3}
\]
for sufficiently large \(p\). For the negative groups use Serre duality and the positive estimate on \(V^\vee\otimes K_X\). In both estimates the initial spread is at most \(5M/e\), unchanged by duality and the canonical twist. Thus the curve spread squared is at most \(3125p/e^2+O(1)\), and the absolute curve slopes are at most this square root plus a fixed constant. The projected second character is fixed. The resulting regularity divided by \(p\) has upper limit at most \(300(5s+1)^4\cdot3125/e^2<L/e\). This also works for every sufficiently large index in a sequence with \(M\le\sqrt p\).

The two outer lines satisfy the same vanishings by Kodaira vanishing and duality since \(eT-p\to\infty\). The two short exact sequences of the monad give the three vanishings for \(B\), first on the center and then on the geometric generic fiber by semicontinuity. For \(Y\supset S\) the inverse images of a general hyperplane and plane in the projection, the last two give
\[
                     H^1(Y,B(-T H))=0 .
\]
No choice of flag on the center is required for this step.

Use the first bound of (1) of [the plane proof](PLANE_DEFECT.md) and put \(D'=e^2vD(B)+O(1)\) equal to that split index difference. As \(j\) increases from \(-T\),
\[
                    h^1(Y,B(jH))\le (T+j)D'
\]
by restriction to \(S\). Going backwards from the first vanishing of (3) for \(B\) gives
\[
    h^2(X,B)\ \le\ \sum_{j=1}^T h^1(Y,B(jH))
               \ \le\ \frac{3T^2+T}{2}D' .                            \tag{4}
\]
Combining (2) and (4) gives
\[
             \liminf D(B)/p\ge 2\epsilon/(9L^2).
\]
Finally [the simultaneous two-loss inequality](OPPOSITE.md) says \(10M^2+\delta\ge D(B)+\epsilon(2p-5M-2\epsilon)\). This proves (1) in both versions.

[Check 294](receipts/294_strict_five.json) verifies the majorization losses, the cubic cancellations and the two sums including their endpoints. It also tests the strict improvement with exact rational arithmetic.
