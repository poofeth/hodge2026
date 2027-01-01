# The smaller rotation has exact input rank 290,000

The following finite choice improves the squared projection to
\[
                 \boxed{\quad \cos^2_Z>0.99897973399.\quad}
\]
It still has six simultaneous directions before averaging. The new fact is that the first transformation does not need a cover to clear its source twists. Its rank vector has gcd one. Thus we can use the strongest row of [the finite symmetric calculation](receipts/45_finite.json).

## The data

Use [the direct kernel](KERNEL.md), with the following changes. On each site use \(D=XI+ZI+JJ\), so that \(D^2=3I\). Specialize the original pencil at \((1,1,1,1)\). [The integer reader](verify_46_integral.py) verifies its ordinary products and the two return equations, including all blocks of multiplicity two. All 320 nonzero entries survive. The interior vertices are strongly connected, and the incoming and outgoing tests have full span at both ends. The source arrows are therefore irreducible. Use the same pencil on each site.

In the first site set \(W=IJ\,D\) and \(F=JJ-XI\). Write
\[
         X=\operatorname{diag}(W/(1+2i),I),\qquad
         Y=\operatorname{diag}(F/(1+2i),0).
\]
Take the two rows of the transformation to be \((X,-Y),(Y,X)\). We have
\(W^t=-W,\ DW=WD,\ DF=-FD,\ W^tF=FW,\ W^tW+F^tF=5I\).
In the notation of [the kernel proof](KERNEL.md) this gives
\[
       A_0=(P(X-Y)+X+Y)/2,\qquad
       B_0=(X-Y-P(X+Y))/2 .
\]
The graph exchange, common shift, target maps, twists and transport of the square are unchanged. All identities (4) used in that proof hold with the new \(D\) repeated on both sites and the new determinant \( |\det B_0|^2=1/10000\). They are checked by integer matrix products, including the real signature \((8,8)\) of \(B_0^{-1}A_0\). The two source polarizations are now **integral** on the original Gaussian lattices, and both have determinant 256 in real coordinates. Dropping the factor two on the dual lattice destroys integrality.

## Why the normalized character is unchanged

For the original reflections \(S,T\) put \(L=W-FS,\ M=F+WS\). The first graph on the first site is given by \(\binom{L}{M}\). Its minors are real. For every two maximal minors their rank-weighted product sum is \(5^4\) times the corresponding sum for \(\binom{I}{S}\), by all 4,900 entries of the integer comparison. The omitted factor \(1/(1+2i)\) on four columns cancels this precisely in the paired determinant. The two-site transformation uses the last row operation of the kernel proof. Put
\[
         N=\begin{pmatrix} M & K\\ K^t L&T\end{pmatrix},\qquad
         V=P-2\operatorname{diag}(L,I)N^{-1}.
\]
All 2,304 inverses exist. The equality of minor products just proved therefore gives the same whole character \(\chi\). Equivalently, pair the two graphs across the two sites and apply the fixed row operation to their stacked minors. The verifier checks the graph identity against the original support data for every \(V\).

The absolute squared determinant of the first graph row restricted to the original support is now
\(\det(N)^2/(2^{16}5^4)\). Thus the new ranks are
\[
         10000\,r_S r_T\,\det(N)^2/(2^{16}5^4).
\]
They sum to 290,000, with gcd one. The final line splitting cannot change this by a common divisor. In fact the ranks agree with the minimum from the earlier five choices. The [exact receipt](receipts/46_integral.json) gives slope denominator 139,675,536, which is prime to 1009. It also gives slope span 36, unequal extreme magnitudes in entry \(00\), and the isolated step from index 22 to 70. The step changes the first reflection from 0 to 1. The corresponding arrow survives since the initial arrow is nonzero, the equivalence preserves it and the pullback on Ext is injective. These verifications give the hypotheses of [the Lie argument](LIE.md).

## The finite output

Take the symmetric power of order \(9\,280\,000\). Add \((38\,480\,111/1009)Q\) in units of \(V\) before inverting and centering. The prime argument at the end of [the symmetric proof](SYMMETRIC_POWER.md) applies to this denominator as well. The first row of [45](receipts/45_finite.json) gives
\[
                   1.79847975425752<a<1.79848444662086.
\]
For the final stable return use [the same rational graph](RETURN.md) with \(3\) in place of \(50\), since this number is just the square of the chosen direction. In particular the polarization multiplier is \(1-3t^2\) for a sufficiently small positive rational graph parameter \(t\). Assertion of a strict lower bound for an actual finite system does not require a numerical choice for this last open condition. The rank 290,000 refers to the input of the symmetric power only.
