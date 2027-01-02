# A modification along a curve with weight one over n

Let \(S\) be a smooth projective complex surface, \(H\) a nef integral divisor with \(H^2=B>0\), and \(G\) a vector bundle of rank \(r\). Normalize slopes by dividing the usual \(H\)-degree per rank by \(B\). Suppose all slopes of \(G\) are in \([-M,M]\) and \(\int_S\operatorname{ch}_2(G)\ge -\delta B\), with \(\delta\ge0\). For a reduced integral curve \(C\) put \(d=H\cdot C>0\), \(\nu:\bar C\to C\) its normalization. Use ordinary degrees on the curve. For every integer \(n\ge1\),
\[
 \boxed{\quad -\mu_{\min}(\nu^*G)
 \ \le\ n B(\delta+rM^2)
       +\frac{(r+1/2)d^2/B+K_S\cdot C+2}{n}.\quad}                    \tag{1}
\]
A bound with \(|K_S\cdot C|\) would be weaker. We need only an **upper** bound on \(K_S\cdot C\). This allows a minimal resolution of a singular surface. The flexible integer \(n\) is essential when \(C\) has large negative self-intersection.

## The two surface inequalities

We record why the slope arguments apply to the nef pullbacks that occur here. If a torsion-free sheaf \(A\) on a smooth surface has all its normalized slopes in \([-v,v]\), then
\[
                    \int\operatorname{ch}_2(A)\le
                        \tfrac12\operatorname{rk}(A)\,v^2 B .         \tag{2}
\]
For an ample polarization, apply [Bogomolov's inequality](https://annals.math.princeton.edu/wp-content/uploads/annals-v159-n1-p04.pdf#page=2)
and the Hodge index theorem to the successive slope factors, as in [the defect test](DEFECT.md). For the nef polarization add a small positive rational multiple of any ample divisor. The upper bound on the ordinary degree per rank for every subsheaf changes by at most that multiple times a fixed upper bound for its ample slope. The analogous lower bound holds for all torsion-free quotients. Pass to the limit. Extremal slopes for the nef integral divisor may throughout be read as bounds for subsheaves and torsion-free quotients. They exist by discreteness and boundedness above of subsheaf degrees, using an embedding in high positive lines.

Under a sequence of point blowups, normalized extremal slopes of a pulled-back bundle for the pulled-back divisor are unchanged. A saturated subsheaf is determined by its generic vector subspace. Its determinant downstairs and the upstairs determinant agree off the exceptional curves, which have degree zero. Use the dual bundle for minimum slopes. Under a finite flat Galois cover of smooth surfaces the same equality holds in characteristic zero. The maximal destabilizing subsheaf is invariant, hence its generic subspace descends by Galois descent. The pullback of the saturated subsheaf downstairs is saturated, since finite flat pullback preserves the torsion-free quotient, as seen by embedding that quotient in a bundle. Thus degrees and the denominator both multiply by the cover degree. The maximal subsheaf here can be defined using maximal rank among those of maximal slope. Saturation and the sum and intersection degree formulas prove its uniqueness also for nef divisors.

## A smooth curve and a finite cover

First suppose \(C\) is smooth. Take a quotient \(G|_C\to Q\) of rank \(b\) attaining the minimum slope. Choose a smooth finite Galois cover \(\pi:S'\to S\) with \(\pi^*C=nD\), \(D\) smooth, possibly disconnected. Here is an explicit choice. For \(n>1\) take two general members \(F_i\) of a very ample system \(|nA-C|\), with \(A\) sufficiently positive. They are smooth and meet each other and \(C\) transversely, without triple intersections. Take the normalization after adjoining the two \(n\)-th roots of sections of \(\mathcal O(nA)\) cutting out \(C+F_i\). The two prime valuations along \(F_i\) give independent roots. Locally one may take roots of units etale locally. At \(C\cap F_1\) the second root extracts a root of a parameter for \(C\), and the quotient of the roots extracts one for \(F_1\). The other crossings work the same way or already involve separate parameters. This gives smooth charts for the normalization, finite flat over the original charts, with the required ramification index. For \(n=1\) use the identity.

Put \(N=\deg\pi\), so \(D\to C\) has total degree \(N/n\). Modify \(\pi^*G\) by the quotient on \(D\) obtained from \(Q\), writing the kernel as \(G'\). It lies between \((\pi^*G)(-D)\) and \(\pi^*G\). Its normalized slopes are therefore in
\[
                       [-M-d/(nB),\,M].
\]
For the lower end one may dualize the generically invertible inclusion. For the Cartier quotient the second character of its pushforward is its degree minus \(b D^2/2\) by Riemann-Roch on a surface and a curve. Hence
\[
       \frac1N\int_{S'}\operatorname{ch}_2(G')
          =\int_S\operatorname{ch}_2(G)
                       -\frac{\deg Q}{n}+\frac{b C^2}{2n^2}.
\]
Apply (2) with \(v=M+d/(nB)\), then multiply by \(n/b\) and use \((a+b')^2\le2a^2+2(b')^2\). This gives
\[
             -\frac{\deg Q}{b}
              \le nB(\delta+r M^2)+\frac{r d^2}{nB}
                                              -\frac{C^2}{2n}.         \tag{3}
\]
The different powers of \(n\) on the degree and self-intersection are the reason for using a cover.

## Passing to the normalization

For singular \(C\), blow up its singular points successively until the strict transform \(C'\) is smooth. At a point of multiplicity \(m_i\ge2\) the self-intersection decreases by \(m_i^2\) and the arithmetic genus by \(m_i(m_i-1)/2\), by adjunction. This terminates since each step decreases the arithmetic genus of an integral projective curve. For the geometric genus \(g\),
\[
 \begin{split}
             (C')^2
               &= C^2-\sum_i m_i^2\\
               &\ge C^2-4(p_a(C)-g)\\
               &=-C^2-2K_S\cdot C-4+4g\\
               &\ge -d^2/B-2K_S\cdot C-4 .
 \end{split}
\]
The first inequality uses \(m_i^2\le2m_i(m_i-1)\), and the last is Hodge index. It also holds for smooth \(C\). Use (3) on this blown-up surface. The normalized slopes, \(B,d\) and the integrated second character are unchanged. This proves (1).

For example on a plane with \(B=1\), \(\delta\le M^2,\ M\ge1\), take \(n=\lceil d/M\rceil\). Then the absolute values of all curve slopes are at most
\[
                       (2r+4)(M d+M^2).                               \tag{4}
\]
Use the dual for the other sign. This covers singular curves too. The [three-space argument](THREE_SPACE_NEF.md) will apply (4) to plane sections which need not be general in their degree.

[Check 286](receipts/286_fractional_curve.json) verifies the cover coefficients, singular point costs, inverse powers and a family in which keeping only \(n=1\) loses the plane estimate.
