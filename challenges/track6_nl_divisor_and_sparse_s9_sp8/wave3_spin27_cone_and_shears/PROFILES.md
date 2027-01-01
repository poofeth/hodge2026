# Two determinant polynomials and a test of the line correction

Consider the full critical character \(\chi\) of [the rotation proof](ROTATION.md). Multiply two copies with slopes scaled by \(x,y\). For the resulting spatial variable \(S\), write
\[
 \begin{split}
  F(x,y,t)&=E\det(S+tQ)^2,\\
  W(x,y,t)&=\tfrac1{192}E\left(\left.\frac{\partial}{\partial r}
                     \det(S+tQ+rI)\right|_{r=0}\right)^2 .
 \end{split}
\]
Both are polynomials, also at the singular parameters. [Receipt 37](receipts/37_profiles.json) gives their full coefficient tables. Entry \(i,j\), starting at zero, multiplies \(x^{2i}y^{2j}t^{2(n-i-j)}\) with \(n=8,7\) respectively.

These two polynomials give the entire first and second character after the coupled inverse. They also check necessary higher character identities for a proposed correction. In particular adding just the zero-slope lines in [the four-block example](COUPLED.md), then centering, fails in **character degree three**.

## Derivation

The critical character is even. For the original stacked pair \(X=S_i+P,\ Y=PS_i-I\) one has
\[
                         PX=XS_i,\qquad PY=-YS_i .
\]
The squared determinant from \(S_i\) is one. Thus conjugation by \(P\) has the effect of negating the slope, including on the polynomial continuation. Conjugation by \(P\) also permutes the input list with weights, so it fixes the character. [Verifier 38](verify_38_packets.py) checks both identities. There is another way to prove this. On the first four-space the odd products of minors vanish. The second is identical. Negate both, then conjugate by \(Q\), which sends \(P\) to \(-P\) and permutes the original lists. This negates the final slope up to the \(Q\) conjugation. The latter fixes the final character by the retained spin brackets. [Verifier 37](verify_37_profiles.py) checks 2,432 odd products for this second proof.

The coefficients of paired minors are entries of the full characters. Thus both polynomials are even in \(x,y\) separately. They are symmetric in these two variables and homogeneous of degrees 16 and 14, so they are even in \(t\) as well. As in [the four-block proof](COUPLED.md), the axial rotation \(G\) may be set to the identity under the sum. Evaluate at \(x=1\), \(y=i\), \(t=j\), where \(2i+j\le n\) and \(i,j\) are nonnegative integers. The same 113,236 orbits and signs suffice, with the two unmatched signs retained for \(W\). The derivative uses the appropriate majority block exactly once. The interpolation solver verifies full rank on these 25 and 20 nodes respectively.

For each regular law let \(V=(S+tQ)^{-1}\) with determinant-square weighting. Write
\[
             E'V=\mu Q,\qquad
             E' h_V^2/2=wZ+\alpha h_Q^2/2 .
\]
Here the prime on the expectation means **after** weighting. The coefficients before subtracting the mean satisfy
\[
         \mu=F'/(16F),\qquad
         w=W/F,\qquad
         \alpha=(F''-768 W)/(240 F),\qquad
         d=\mu^2-\alpha .                                             \tag{1}
\]
Primes on \(F\) differentiate in \(t\). For the last identity involving \(F\), the two determinant derivatives give \(4 E'(\operatorname{tr}QV)^2-2 E'\operatorname{tr}(QVQV)\) after division by \(F\). The first expectation is \(64(3w+\alpha)\). In the second the \(Z\) part cancels. Of the 36 symmetric words, 20 commute with \(Q\) and 16 anticommute with it. On the six words of variance three the corresponding counts are 2 and 4. Thus \(20-16+2(2-4)=0\), leaving \(8\alpha\). These formulas also hold in polynomial form on the singular locus. They agree with all four independently computed values in [36](receipts/36_moments.json).

## Higher characters

For a proposed full-spin invariant character this same determinant profile must be even in the line shift. The top exterior coefficient defining it is invariant when rotating \(Q\) to \(-Q\). In fact it must be radial on the \(P,Q\) plane. In the symmetric setting the latter implies a useful coefficient identity at every power. Let \(F_*,W_*\) be the two polynomials of such a normalized character, as functions of \(t\). When differentiating twice in \(P\) at \(tQ\), radiality gives \(F_*'/t\). In (1) the first expectation for \(P\) is \(192w\), and the second is \(-8\alpha\) by anticommutation. Consequently
\[
                 15 F_*'/t-F_*''=10752 W_* .                          \tag{2}
\]
This tests seven even coefficients, from \(t^{14}\) down to \(t^2\) in \(F_*\). It is only a necessary test.

For the output \(V\) at shift \(s\), the new profile is
\[
     F_V(t)=\frac{t^{16}F(x,y,s+1/t)}{F(x,y,s)},\qquad
     W_V(t)=\frac{t^{12}W(x,y,s+1/t)}{F(x,y,s)} .
\]
Use the determinant product, and for the second identity use
\[
 (V+tQ)^{-1}=Q/t-t^{-2}Q(S+(s+1/t)Q)^{-1}Q .
\]
Now take \(x=1,\ y=4/9,\ s=8/5\). The extra line fraction \(p=d/\mu^2\) from (1) with common mean subtraction \(m_0=(1-p)\mu\) gives the centered profile
\[
                   (1-p)F_V(t-m_0)+p(t-m_0)^{16}.
\]
The coefficients on \(t^{16},t^{15},t^{14}\) are \(1,0,384(1-p)w\) exactly as intended. But the coefficient of \(t^{13}\) is strictly between \(-1.601\) and \(-1.600\), by [the interpolated calculation](receipts/37_profiles.json). Thus this one-sided correction cannot be an irreducible equality case. The [positive construction with opposite choices](PACKETS.md) below keeps the higher characters.
