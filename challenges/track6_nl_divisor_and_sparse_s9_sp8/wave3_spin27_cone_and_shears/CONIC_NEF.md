# A quadratic nef and regularity bound in all dimensions

Let \(G\) be a rank \(r\) vector bundle on \(\mathbb P^N_{\mathbb C}\), \(N\ge2\). Write \(H\) for its hyperplane polarization. Suppose
\[
 \begin{split}
       &\text{all summand degrees on a general line lie in }[-U,U],\\
       &\operatorname{ch}_2(G)\cdot H^{N-2}\ge -U^2,\qquad U\ge1.
 \end{split}
\]
Then with \(a_r=300(r+1)^3\) the bundles \(G(m)\) and \(G^\vee(m)\) are nef for every integer \(m\ge a_r U^2\). In particular, for
\[
           m_0=\lceil a_r U^2\rceil+1,\qquad
              R=(r+1)m_0+\lceil rU\rceil,                              \tag{1}
\]
both are \(R\)-regular in the sense of Castelnuovo and Mumford, using the **untwisted** \(G,G^\vee\). No semistability condition or upper bound on higher Chern classes is used. This gives another proof of [the three-space result](THREE_SPACE_NEF.md) and handles the positive-twist first cohomology question there in dimension four. The constant is deliberately loose. For previous polynomial estimates with splitting data, see [Bertone and Roggero](https://arxiv.org/pdf/0804.2985#page=1).

## The surface of conics

Take any nonconstant map \(g:C\to\mathbb P^N\) of a smooth connected projective curve. Set \(L=g^*\mathcal O(1)\) of degree \(d>0\). On a finite cover \(j:C'\to C\) of degree \(n\) from another smooth connected curve choose
\[
              j^*L=M^2,\qquad 0\ne s\in H^0(C',M).
\]
For example use the double cover given by taking a square root of the ratio of two general sections of \(L\), followed by normalization. The zero divisors are reduced and disjoint by generation, Bertini and characteristic zero. The cover ramifies at their points. The half pullback of the first zero divisor is integral, giving \(M\) and \(s\). Put \(D=\deg M=nd/2\).

Let \(S=\mathbb P_{C'}(\mathcal O\oplus M)\), with the convention of one-dimensional quotients, tautological class \(\xi\), and ruling fiber \(F\). The two quotient sections \(C_0,C_\infty\) come from the quotients to \(\mathcal O,M\), respectively. We have
\[
           C_\infty\sim\xi,\quad C_0\equiv\xi-D F,\qquad
           \xi^2=D,\quad \xi F=1,\quad \xi\text{ nef}.
\]
For instance \(C_0\) is the zero divisor of the map from \(M\) into the tautological line. The line \(\xi\) is nef since both summands are nef on the curve.

Use the two components \(u,v\) of the universal quotient in a frame, with \(v\) the map from \(M\). Write \(X\) for the tuple of sections of \(M^2\) defining \(g j\). For constant vectors \(P,Q\) of length \(N+1\), use the system of \(2\xi\)
\[
                 P u^2+Q s u v + X v^2.                               \tag{2}
\]
It maps \(C_0\) to a fixed point, and on \(C_\infty\) the map is \(g j\).

We can choose \(P,Q\) so (2) has no common zero and so a general ruling maps isomorphically to a conic satisfying [the conic bound](CONIC_SLOPE.md). For \(N\ge3\) a general line spanned by \(P,Q\) misses \(g(C)\), so the assertion about zeros follows at once, even at the zeros of \(s\). For \(N=2\) take a general line not containing the image with \(P\) off the image. Only finitely many points of \(C'\) map to that line. Where \(s\ne0\) write \(X=\alpha P+\beta Q\) in the chosen frames. Here \(\beta\ne0\). Vary the nonzero scale \(c\) of \(Q\) in (2). A common zero requires
\[
                        \alpha+\beta^2/(c s)^2=0.
\]
This excludes at most two scales at each point. At \(s=0\) the two pure square terms cannot vanish together by independence. Thus base-point-freeness holds on a nonempty open set of choices by properness.

For the conic condition fix one point of \(C'\) where \(s\ne0\). At that point varying \(P,Q\) gives the whole family of parametrized conics with that prescribed value at \([0:1]\), using the common scalar normalization of the last coefficient. A nonempty open set gives the required splitting bound, by (1) of [the conic proof](CONIC_SLOPE.md). Intersect these two opens. The conic property persists on a neighborhood of the chosen point, hence for general fibers. Denote the resulting morphism by \(f:S\to\mathbb P^N\).

## Using the contracted section

Consider any saturated subsheaf \(A\) of \(f^*G\) of rank \(b\). It is locally free on the smooth surface. Its quotient is torsion-free, so restriction to any smooth curve remains injective. In particular
\[
       c_1(A)\cdot C_0\le0,\qquad
       c_1(A)\cdot F\le 24 b(r+1)U .
\]
The first inequality uses a trivial bundle. The second uses a general ruling with the prescribed conic splitting. Thus
\[
                    \frac{c_1(A)\xi}{bD}\le24(r+1)U .
\]
Apply the same argument to the dual. All slopes for \(\xi\) divided by \(D\) therefore lie in \([-W,W]\) for \(W=24(r+1)U\). The negative second character divided by \(D\) is at most \(4U^2\), since \(f^*H=2\xi\).

Now \(C_\infty\) is a **smooth** curve with \(\xi C_\infty=C_\infty^2=D\). Use the ordinary modification (3) of [the surface calculation](FRACTIONAL_CURVE.md) with \(n=1\) in that formula, or directly modify along \(C_\infty\) without another cover. It gives
\[
      -\mu_{\min}((g j)^*G)
                 \le D\big(4U^2+r W^2+r-1/2\big).
\]
A quotient on \(C\) pulls back to one on \(C'\), multiplying its degree by \(n\). Consequently
\[
                 -\mu_{\min}(g^*G)\le
              \tfrac d2(4U^2+576r(r+1)^2 U^2+r-1/2)\le a_r d U^2 .
\]
Apply also to the dual. This proves nefness on the two projective bundles by testing all curves as in [the three-space proof](THREE_SPACE_NEF.md). No genericity of \(g(C)\), or bound on its genus or singularities, has been used.

## Regularity

The twist by \(m_0\) makes the bundles ample. As in [the projective-bundle calculation](THREE_SPACE_NEF.md), Kodaira vanishing on the projective bundle gives, for \(i>0\),
\[
            H^i(\mathbb P^N,G(j))=0
           \quad\text{if}\quad j\ge (r+1)m_0+\deg G-N-1 .
\]
Indeed the extra tautological twist is \(r+1\) and \(K_{\mathbb P^N}=\mathcal O(-N-1)\). Now \(|\deg G|\le rU\), so all twists \(R-i,\ 1\le i\le N\), lie in this range, also for the dual. This proves (1). For \(N=1\) splitting already gives the corresponding linear estimate.

[Check 291](receipts/291_conic_nef.json) tests the section intersections and degrees, the forbidden scales, the two factors of two from the cover and the conics, and the regularity bound. [The fourfold application](QUADRATIC_REGULARITY.md) gives a sharp exponent in the original rank-five problem.
