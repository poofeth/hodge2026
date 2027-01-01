# An explicit test for negative twists on the fourfold

Let \(V\) be a bundle with central character \(5+bZ|_X\), \(b\ge0\). Use the fixed fourfold cut by twelve copies of \(t\theta\). Use \(H=e\theta\) very ample and normalize slopes by \(h=\int_X H^4=t^{12} e^4 16!\) as in [the monad argument](MONAD.md). If \(\mu_{\max}(V)\le M\), put
\[
    \kappa=12t/e,\quad
    w=\left\lceil \sqrt{3125 M^2+\frac{992b}{5e^2}}\right\rceil,\quad
    q=w+\lceil\kappa\rceil+4,\qquad
    N(M)=q+5(2q+1)(h q+1).
\]
Then for every integer \(n\ge N(M)\),
\[
             H^1(X,V(-n))=H^1(X,V^\vee(-n))=0.                       \tag{1}
\]
Twist notation in this note uses \(H\). The bound is deliberately loose. It grows quadratically in \(M\) for fixed \(X,H,b\). It will allow us to test possible extensions in the [outer terms of a monad](OUTER.md) without knowing a classifying space for the central bundles.

## Restriction

Take a very general successive flag of a threefold \(Y\), surface \(S\), and curve \(C\) in \(X\), each cut by \(H\). Write \(s_i\) for the slope spread, maximal minus minimal, after \(i\) cuts, still dividing degrees by \(h\). Duality preserves spread. The starting spread satisfies \(s_0\le5M\) since the sum of the five slopes is zero. The normalized discriminant on the first three varieties is
\[
        D=\frac1h\int_X(2\cdot5c_2-4c_1^2)H^2
                   =16 b/e^2 .
\]
Here \(\int_X\theta^2 Z=-8t^{12}16!/5\). Apply the one-step inequality in the **proof** of [Langer's Addendum, Theorem 4.1 prime](https://annals.math.princeton.edu/wp-content/uploads/annals-v160-n3-p10.pdf#page=3), in characteristic zero. The printed statement repeats the maximal slope in the difference. The one-step estimate in the proof explicitly uses maximum minus minimum. It gives
\[
               s_{i+1}^2\le5s_i^2+2D/5,\qquad 0\le i\le2 .
\]
All the relevant powers of the polarization have the same top degree \(h\) on the successive cuts. Iteration gives the bound \(w\) for all the spreads, since \(1+5+25=31\). Hence every normalized slope of \(V\) and of \(V^\vee\) on these varieties lies in \([-w,w]\).

## From the surface to the fourfold

Use \(E=V^\vee\otimes K_X\) or \(V\otimes K_X\), restricted to these varieties as needed. The degree of \(K_X\) in the chosen units is \(\kappa\). We have \(K_S=(K_X+2H)|_S,\ K_C=(K_X+3H)|_C\). Thus \(H^1(C,E(j))=0\) for \(j>w+3\) and \(H^2(S,E(j))=0\) for \(j>w+2\), by duality and the slope bound.

On the curve a bundle with maximal degree per rank at most \(d\ge0\) has at most its rank times \(\lfloor d\rfloor+1\) sections. Twist down by that many distinct points and use negative maximal slope. Both \(C,S\) have \(H^0(E(j))=0\) for \(j<-q\). Restricting sections successively to \(C\) now gives
\[
   h^0(S,E(q))\ \le\ \sum_{j=-q}^q 5\big(h(q+j)+1\big)
                      =5(2q+1)(hq+1)=B .
\]
The Euler characteristic is nonnegative. In fact with \(m=q-2\), duality on \(S\) and Riemann-Roch give
\[
      \chi(S,E(q))=5\chi(\mathcal O_S)+\frac{5h}{2}m(m+2+\kappa)
                                     -\frac{8b h}{5e^2}>0 .
\]
The surface has positive \(\chi(\mathcal O_S)\) since its \(K_S^2\) and second Chern number are positive by the complete intersection formula. The last two terms have nonnegative sum by the definition of \(w\). Thus \(h^1(S,E(q))\le B\).

For \(j>q\) the maps \(H^1(S,E(j-1))\to H^1(S,E(j))\) are surjective by the curve vanishing. If there is equality of dimensions, sections of \(E(j)\) on \(C\) lift to \(S\). This continues at all larger twists. Indeed take two sections of \(H\) on \(S\) without common zero on \(C\), possible by dimension. Their pencil sequence on \(C\) after twisting has kernel \(E(j-1)\) and cokernel zero for the map \(E(j)^2\to E(j+1)\). Thus all sections in the next degree are products of lifting sections and the pencil, by \(H^1(C,E(j-1))=0\). Iterate. The first cohomology dimensions would therefore stay constant, which by Serre vanishing means they are already zero. Positive dimensions decrease strictly, proving \(H^1(S,E(n))=0\) for \(n\ge q+B\).

The restriction sequence to \(S\subset Y\) gives injections \(H^2(Y,E(n))\to H^2(Y,E(n+1))\) in this range, so these groups vanish by Serre. The same step for \(Y\subset X\) kills \(H^3(X,E(n))\). Duality proves (1). One may subtract the displayed surface Euler characteristic from \(N(M)\) by retaining it in the calculation of \(h^1\).

[Check 126](receipts/126_vanishing.json) verifies the spread constants and computes the surface index independently by fourteen Koszul differences. It detects an error of one unit in the numerator of the discriminant term, and a planted equality of two positive dimensions in the descent step.
