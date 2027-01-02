# A single nonsplit line among arbitrarily many outer twists

Keep the full character \(5+bZ\) on the fourfold. Use the [outside gap notation](OUTSIDE_GAP.md), with any integral outer levels \(y\), including zero. Let \(M=\mu_{\max}(V)\), \(T=4M,\ n=\lfloor T\rfloor+1\). Define
\[
 \begin{split}
 J_s(p)&=\epsilon\big(p^4-(p-1)^4-4n^3-s^2(2p-1-2n)\big)
                                             &&(p>n),\\
 J_s(p)&=0                                  &&(p\le n).
 \end{split}                                                            \tag{1}
\]
Here \(s=0\) or \(T\), and \(\epsilon=1/16\) on the center. A six-dimensional branch version below has \(\epsilon=1\).

Write \(Q=B/A\), so \(0\to V\to Q\to C\to0\). Choose a line summand at level \(p>0\) of \(C\) whose inclusion does not lift to \(Q\). Choose also, if available, a line summand of \(A\) at level \(-q<0\) with the analogous failure in the dual monad. Use zero for an absent choice. If the outer lines of \(A\) are all negative and those of \(C\) all positive these failures are exactly the failures to lift to the middle bundle, by the vanishing of first Ext from a higher polar line to a lower one.

For the filtered or split middle in (1) of the [gap proof](OUTSIDE_GAP.md), now with **arbitrary signs**, put
\[
       \Gamma=\frac{96}{5}\sum_i b_i u_i^2,\qquad
       R_T(z)=\sum_{|x|<T,\ x\in z} x^2(T^2-x^2).
\]
Then
\[
 \boxed{\begin{aligned}
 J_0(p)+J_0(q)+\Gamma &\ \le\ 260 M^4,\\
 J_T(p)+J_T(q)+\Gamma+ R_T(u) &\ \le\ R_T(y).
 \end{aligned}}                                                        \tag{2}
\]
The first bound applies to any middle bundle if \(\Gamma\) is replaced by
\(\sum\lambda_i(B)^4-24\int_X\operatorname{ch}_4(B)/\int_X\theta^4\), possibly negative. Neither bound uses the number of lines or a gap between adjacent levels.

For instance let \(P=\max(p,q)\to\infty\) with \(\Gamma\ge-o(P^3)\). Then
\[
         \liminf M/P^{3/4}\ \ge\ (4\epsilon/260)^{1/4}.
\]
The second inequality excludes even \(M=o(P)\) under this sign bound when \(\sum_{|y|<4M} y^2=O(P)\). Indeed \(J_T(P)\sim4\epsilon P^3\) then and the right side is \(o(P^3)\). One sufficient condition on signed blocks for both results is \(\sum_{b_i<0}|b_i|u_i^2=o(P^3)\). These are consequences for these monads only. The existence of an arbitrary rank-five representative with bounded maximum remains open.

## The loss at every integer

For \(t\ge0\) use \(H_E(t)=\sum_i(\lambda_i(E)-t)_+\). We show
\[
                 H_C(k)-H_Q(k)\ \ge\ \epsilon
                           \qquad (n\le k<p,\ k\in\mathbb Z).          \tag{3}
\]
Take the initial slope subobject \(W\) of \(Q\) above \(k\), possibly zero. A positive-rank intersection would contribute strictly negatively to its degree minus \(k\) times rank, since \(k>M\). The image in \(C\) contributes at most \(H_C(k)\). Thus equality of the tails requires zero intersection and an image \(I\subset C\) reaching the full tail. This also follows by the [slope test](TAILS.md).

Such an \(I\) contains \(C_{>k}\) off codimension two. In fact intersect with \(C_{>k}\) and project to the other lines. The latter contribute at most zero. Every nonzero quotient of positive rank from \(C_{>k}\) has slope strictly above \(k\) after its torsion is removed. Any torsion quotient has nonnegative degree, strictly positive in case of divisorial support. Thus the intersection with the high sum must have full rank there and no divisorial loss. Since \(W=I\) as sheaves under the projection, the inverse gives a lift of the prescribed line off codimension two. It extends on the smooth fourfold as a map into the bundle \(Q\), contradicting the choice. Both tails are multiples of \(\epsilon\), proving (3).

By subadditivity for \(B\), the difference
\[
                    H_A(t)+H_C(t)+H_V(t)-H_B(t)
\]
is nonnegative everywhere. It is at least \(\epsilon\) on \([n,p-1]\) and at least \(\epsilon(p-t)\) on \([p-1,p]\) when \(p>n\). Indeed it is concave on each of these unit intervals, since the sums from \(A,C\) are linear there, \(H_V=0\), and \(H_B\) is convex. At the integer points use (3). Apply the same proof on the other side using the dual monad and \(q\). No simultaneous assumption on many independent extension classes is involved.

## Integration

For \(s=0,T\) take \(\phi_s(t)=(t^4-s^2t^2)_+\). The second derivative on \(t>s\) is \(12t^2-2s^2\), and the jump of the first derivative at \(s\) is nonnegative. A sum of \(\phi_s\) over slopes equals the integral of the positive and negative tails against this second derivative measure on the positive axis. This follows by integrating the derivative twice, since the value and first derivative at zero vanish. For \(p>n\) the loss just found is at least
\[
       \epsilon\left(\int_n^{p-1}(12t^2-2s^2)\,dt+
                 \int_{p-1}^p(p-t)(12t^2-2s^2)\,dt\right)=J_s(p).
\]
Add the dual loss. The sum for the middle slopes dominates the sum for the \(u_i\), as in the gap proof. At \(s=0\) the five slopes of \(V\) contribute at most \(4M^4+(4M)^4\). The fourth-character identity gives the first inequality. For an arbitrary middle term its fourth numerical character is \(\sum y^4\) by additivity, giving the other version. At \(s=T\) the contribution of \(V\) vanishes. Expanding \(\phi_T\) and using the second and fourth moments gives the second inequality.

## On a whole branch

One can use the larger degree unit of [the generic trait](OPPOSITE.md) if the monad and the outer decompositions are present over one six-dimensional branch. Keep the central \(M\), since the maximum does not increase. For the filtered version ask also that the numerical hypotheses on the middle term hold there. A lifted filtration suffices. The fourth-character numbers of the whole bundles are constant, and the degree of the line in question is unchanged.

When \(p>n\), failure to lift a given inclusion on the center persists on the geometric generic fiber. If it lifted, use the extension of a generic map over a trait after multiplication by a minimal nonnegative power of its uniformizer, as in the trait proof. If this power is positive a nonzero map from the line into \(V\) appears on the center, impossible by slope. Power zero would lift the central inclusion. The dual argument applies to \(q\). Thus one can run (3) with the integer degree unit on that fiber.

[Check 270](receipts/270_outside_cost.json) integrates the two losses independently and tests ranks, ties at the cut, dense consecutive twists, and the failure when the chosen line lifts.
