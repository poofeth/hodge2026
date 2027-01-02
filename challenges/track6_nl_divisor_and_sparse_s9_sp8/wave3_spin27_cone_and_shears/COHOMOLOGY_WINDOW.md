# A five-term monad cannot hide an unbounded range of twists

There is a slope obstruction independent of the slopes, ranks and regularity of the **two input bundles**. It applies even with maps from the highest block to all lower ones. The key is to compare the cohomology of the same two bundles at several twists. The two signs must exchange exactly as described below.

Use the fourfold \(X\) and the very ample \(H=\Theta^e\) of [the curve test](CURVE.md), with degrees divided by \(h=\int H^4\). Suppose \(D_+,D_-\) are any two bundles whose central characters differ by \(bZ|_X,\ b\ne0\). In particular they may be any presentation of the classes of [the tower](TOWER.md), with either ordering. Write the two bundles \(E,F\) using the signed polynomial
\[
                  p(T)=\sum_{j=l}^u p_jT^j,\qquad p_lp_u\ne0.
\]
At exponent \(j\), put \(p_j\) copies of \(D_+(j)\) into \(E\) and \(p_j\) copies of \(D_-(j)\) into \(F\) if the coefficient is positive. For a negative coefficient use the absolute number and interchange the two bundles. Extra identical summands on the two sides are allowed, including ones of unbounded complexity. The sums in this assertion are actual central direct sums, or more generally have the same cohomology dimensions at every twist.

Consider any three-term monad at the center of the form
\[
              A\longrightarrow E\oplus B_0
                    \longrightarrow F\oplus C_0 .                      \tag{1}
\]
Its composite vanishes, the first map is a subbundle inclusion, the second a surjection. Assume its cohomology \(V\) has rank five, first character zero and central character \(5+bZ|_X\) with \(b>0\). Allow \(A,B_0,C_0\) to be arbitrary sums or successive extensions of trivial lines. The analogous dual statement follows by dualizing the monad. No block condition on the maps or genericity is needed. There is an explicit function \(N_2(M)=O_{X,H,b}((1+M)^5)\) below such that
\[
        \boxed{\qquad \mu_{\max}(V)\le M
                    \quad\Longrightarrow\quad u-l<2N_2(M).\qquad}      \tag{2}
\]
This proves divergence of the maximal slope if the width tends to infinity. For the existence of a uniform bound on width, one may replace the trivial lines by any fixed bounded collection of bundles in \(A,B_0,C_0\), of unbounded total multiplicity. The numerical function then also needs their uniform vanishing range. The proof works for fixed ranks other than five with the vanishing range changed accordingly.

For example take
\[
       p(T)=1-(1-T^a)^5=5T^a-10T^{2a}+10T^{3a}-5T^{4a}+T^{5a}.
\]
This is precisely the positive Koszul expansion of [the rank-eight construction](FIXED.md). For any \(a>0\) it preserves the class on the whole joined scheme. In (1) one can take \(B_0=\mathcal O^{j+5}\), \(A=\mathcal O^j\), \(C_0=0\), putting the highest positive powers in the last map as well as in the middle term. Even if every positive column is nonzero and the full product over \(S_h\) is zero, the width \(4a\) must be smaller than \(2N_2(M)\). Unlike [the separate level argument](CUT_LEVELS.md), this conclusion holds with no comparison of \(a\) to any numerical invariant of either \(D_+\) or \(D_-\).

## Two one-sided recurrences

Set
\[
            d_i(s)=h^i(X,D_+(s))-h^i(X,D_-(s)),\qquad 0\le i\le4.
\]
Write \(W\) for the kernel of the last map. The product and the endpoint conditions give
\[
              0\to A\to W\to V\to0,\qquad
              0\to W\to E\oplus B_0\to F\oplus C_0\to0 .
\]
Take \(N\) so that for \(W,B_0,C_0\) the groups in degrees zero through two vanish at twists \(n\le-N\), and those in degrees two through four vanish at \(n\ge N\). It suffices to have these vanishings for \(A,B_0,C_0,V\). Uniform existence follows immediately from [boundedness](CURVE.md), Serre vanishing, duality and the extension sequences. This already proves the uniform form of the result using the next argument.

Use the second sequence. The two adjacent vanishings for \(W\) give
\[
 \begin{array}{ll}
   \sum_j p_jd_i(n+j)=0 & (n\le-N,\ i=0,1),\\[2mm]
   \sum_j p_jd_i(n+j)=0 & (n\ge N,\ i=2,3,4).
 \end{array}                                                           \tag{3}
\]
For the first line \(d_i\) is zero far to the left, by Serre vanishing and duality for this particular pair. Solve forward using \(p_u\ne0\), obtaining \(d_i(s)=0\) for **every** \(s\le u-N\). In the second line solve backward from the eventual zero using \(p_l\ne0\). Then \(d_i(s)=0\) for every \(s\ge l+N\). No estimate on either starting point is needed. These recurrences use the equality of the two lists of twists with opposite signs. Hodge or Hilbert polynomial equality in place of cohomology in (3) would not suffice.

If \(u-l\ge2N\), there is at least one integer where all five differences vanish. But at every \(s\) the alternating sum is
\[
 \begin{split}
 \sum_i(-1)^i d_i(s)
   &=-384b\sum_{i=0}^{12}(-1)^i\binom{12}i(es-it)^{14}\\
   &=-192b\,14!\,t^{12}\big((es-6t)^2+t^2\big)\ne0 .                  \tag{4}
 \end{split}
\]
The first equality is [the primitive index](FIXED.md). For the second apply twelve successive integrations of the twelfth derivative over \([0,t]\). The sum of twelve independent uniform variables has mean \(6t\) and variance \(t^2\). Thus even a one-integer overlap is impossible. If the input difference has some other nonzero index polynomial of degree \(d\), the same argument gives \(u-l<2N+d\).

## An explicit bound in terms of the output slope

Here is one choice of \(N_2(M)\). The size is not claimed optimal. Use the two bundles \(G=V\) and \(V^\vee\otimes K_X\). For \(i=2,3\) denote by \(P_i(G,n)\) their Euler characteristics after restriction to dimension \(i\) in a general flag cut by \(H\), with twist \(n\). They are integers computed by
\[
 \begin{gathered}
       P_i(G,n)=\sum_{j=0}^{4-i}\sum_{l=0}^{12}
              (-1)^{j+l}\binom{4-i}{j}\binom{12}{l}
                       (5x^{16}-384 b x^{14}),\\
       x=e(n-j)-tl+\sigma,\qquad
          \sigma=0,\ 12t\quad\text{for the two choices of \(G\)} .
 \end{gathered}
\]
Define
\[
 \begin{split}
   \kappa&=12t/e,\qquad
   w=\left\lceil\sqrt{3125 M^2+992 b/(5e^2)}\right\rceil,\quad
   q=w+\lceil\kappa\rceil+5,\\
   U_i(n)&=5\left(h\binom{n+q+i-1}i+\binom{n+q+i-1}{i-1}\right),\\
   m&=q+1+\max_G\{U_2(q)-P_2(G,q)\},\\
   N_2(M)&=m+\max_G\{U_3(m)-P_3(G,m)\}.                               \tag{5}
 \end{split}
\]
The maxima are nonnegative as seen below.

On the very general flag \(X\supset Y\supset S\supset C\) use [the restriction estimate](VANISHING.md). All slopes of both untwisted \(V,V^\vee\) on the flag lie between \(-w\) and \(w\). Thus \(G(n)\) has no sections in each dimension for \(n<-q\). On \(C\) it has at most \(5(h(n+q)+1)\) sections for \(n\ge-q\), and no first cohomology for \(n\ge q\), by duality. Successive hyperplane sequences give upper bounds \(U_2(n)\), \(U_3(n)\) on the numbers of sections, by summing the curve bound once and twice.

For \(n\ge q\), second cohomology on \(S\) vanishes by duality and \(K_S=(K_X+2H)|_S\). Thus first cohomology at \(q\) has dimension at most \(U_2(q)-P_2(G,q)\). Thereafter its dimension drops strictly until zero by [the pencil argument](VANISHING.md). In particular it vanishes at every twist at least \(m-1\). On \(Y\), the restriction sequence now gives vanishing of second and third cohomology for twists at least \(m-1\), by injection into the next twist and eventual Serre vanishing.

At \(m\) on \(Y\), first cohomology therefore has dimension at most \(U_3(m)-P_3(G,m)\). The maps to consecutive larger twists are surjective by vanishing on \(S\). Suppose dimensions agree from \(j-1\) to \(j\) for \(j>m\). Then all sections at \(j\) on \(S\) lift to \(Y\). Three sections of \(H\) on \(Y\) have no common zero on \(S\) for general choice. Their Koszul complex on \(S\) shows that every section at \(j+1\) is a sum of products of these with sections at \(j\), using vanishing of first cohomology at \(j-1\) and second cohomology at \(j-2\). Hence all lift again. Iterate and use Serre vanishing. This proves strict drop while the dimension is positive. At every twist at least \(N_2(M)\), all positive cohomology on \(Y\) vanishes. Restricting from \(X\) to \(Y\) proves the required vanishings in degrees at least two on \(X\). Use the second choice of \(G\) and duality to get vanishing through degree two on \(X\) at the opposite twists. The trivial lines satisfy the same tests by Kodaira vanishing and duality.

Finally \(q=O(1+M)\), \(m=O(q^2)\), and the cubic coefficients in \(U_3(m)\) and \(P_3(G,m)\) are both \(5h/6\). Their difference is \(O((m+q)^2(1+q))\), proving the asserted growth.

[Check 165](receipts/165_window.json) verifies the two recurrences for arbitrary signed shifts, the index formula, the flag bounds and cancellation of the cubic term. It includes a fault where omitting the middle cohomology allows an overlap. The conclusion does not rule out bounded-width monads or multiple independent input pairs with different twist polynomials.
