# Rank-one and rank-two divisor changes still cost quadratic defect

On the central fourfold write \(E\) for the rank-five output of [the interleaved construction](INTERLEAVE.md), with any of its allowed maps. The input pair and its common rank \(s\) can vary. Use principal units throughout, absorbing the fixed multiplier \(e\) of the very ample line into the positive integral spacing \(a\). Set
\[
      p=s+4,\qquad P=pa,\qquad q=2p-5,\quad
      w=p+31+s,\quad R=2w+1,\quad b_j=R(15q+j)\quad(1\le j\le q).
\]
Thus \(P\) is the largest exponent. Take \(P\to\infty\) and assume the two input bundles have no positive cohomology after twists of degree at least \(P\), and no cohomology below degree four after twists of degree at most \(-P\), also with arbitrary flat factors. These are sufficient separations. One can arrange them for each pair by uniform Serre vanishing and duality.

Let \(D\subset X\) be a polar Cartier divisor of class \(d\theta\), with no smoothness requirement, and let \(Q\) be a bundle on \(D\) of rank one or two with determinant in a polar class \(c\theta|_D\), allowing flat factors. Suppose
\[
                    0\longrightarrow U\longrightarrow E
                             \longrightarrow i_*Q\longrightarrow0 .
\]
Then for a constant \(C_0>0\) independent of all these choices, at sufficiently large \(P\),
\[
                            \boxed{\quad D(U)\ge C_0 P^2 .\quad}       \tag{1}
\]
Here \(D(U)\) denotes the second-character defect in [the surface estimate](SURFACE_PROFILE.md), and \(D\) without an argument denotes the divisor. A line twist leaves the defect unchanged. No preservation of the character in degrees three or four is assumed, or even of the polar coefficient in degree two. The determinant hypothesis holds if the second character has changed only by a polar square, by [the divisor restriction argument](DIVISOR.md).

## A necessary reflection

Take the general surface \(S\) of [the surface estimate](SURFACE_PROFILE.md). Put \(K_S\equiv k_S\theta\), with \(k_S\) even. Then \(C=D|_S\) is Cartier with dualizing line \(K_S(D)|_C\). The restriction sequence of the modification remains exact. Write \(c'=2c\) for a line and \(c'=c\) for a plane quotient. Thus \(Q^\vee\) is \(Q\) tensored with a line of class \(-c'\theta\) on \(D\) coming from \(X\). Use the determinant identity in rank two and [extension of the line in rank one](DIVISOR.md).

For an integer \(z\) put \(t=k_S/2-z\). Duality on \(C\) expresses \(h^0(C,Q(t))\) minus the reflected section number as its index, affine linear in \(t\). The reflected twist is \(k_S+d-c'-t\), allowing a fixed flat difference, so the reflected argument is
\[
                             z'=c'-d-z .
\]
Indeed the torsion-free rank of the ambient line here is one, and duality for \(Q|_C\) uses its locally free dual even when the curve is nonreduced. Write \(F(z)=h^0(S,E(t))\) and \(F'(z')\) for the analogous count with that fixed flat difference. Set \(u_i=\lambda_i(U)\). The two restriction sequences and (1) of [the surface estimate](SURFACE_PROFILE.md) give
\[
 F(z)-F'(z')=\text{affine function of }z+
       \frac{v_S}2\sum_{i=1}^5\big[(u_i-z)_+^2-(u_i-z')_+^2\big]
                                                   +O(1+D(U)).        \tag{2}
\]
In fact the discrepancy between sections of \(E\) modulo those of \(U\) and sections of \(Q|_C\) is at most \(h^1(S,U(t))\), and the same applies to the reflected argument.

For an integer \(N=\lfloor P/100\rfloor\) use
\[
        T_N f(z)=f(z-2N)-2f(z-N)+2f(z+N)-f(z+2N).
\]
This annihilates polynomials through degree two and sends \((u-z)_+^2\) to a nonnegative function supported on \(|z-u|\le2N\) with value \(2N^2\) at \(z=u\). For example with \(v=|z-u|\) the values on intervals \(0\le v\le N,\ N\le v\le2N\) are \(2N^2-v^2,(2N-v)^2\). Reversing the argument negates \(T_N\). Thus
\[
                    T_N F(z)+T_N F'(z')\ge-O(1+D(U)).                \tag{3}
\]

## Where the test is exact on the input

Count each line in the target of the interleaved presentation positively and each in the source negatively. For \(z\ge 2P\) we have \(T_N F(z)=0\). For \(z\le-100P\) the value is
\[
    \frac{v_S}2\sum_x \operatorname{sign}(x)\,
                          T_N\big((x-z)_+^2\big)+O(1),               \tag{4}
\]
using the signed line exponents \(x\) in this window, provided only a bounded number lie within distance \(2N\). Both statements hold for \(F'\) as well. In the negative range all the unknown blocks, with exponents between \(-31a\) and zero, have vanishing higher cohomology on the surface by the assumptions and the Koszul sequence. Their section counts are index polynomials annihilated exactly. In the positive range these blocks contribute no sections or first cohomology. Polar lines at distance greater than a fixed constant from a transition have just the positive index polynomial or zero for the section count, with no first cohomology. For the lines within the window, the difference from the indicated square and any first cohomology are uniformly bounded by surface Riemann-Roch and vanishing outside a fixed interval. To avoid any issue at a window boundary one may include a fixed extra distance there. The exact sequence of the presentation bounds the remaining error by first cohomology of the sources. In the windows used below at most two polar terms can be close, independently of \(s\).

## Three input locations suffice

The exponents past the short initial terms occur in pairs around the numbers \(-t b_j a\), \(1\le t\le15\), each offset of magnitude at most \(wa\). At \(t=1,\ j\le p\) the negative line is at \((-b_j+j)a\) and its positive partner is at \(-b_j a\). At \(t=15\) the pairs are spaced by \(15Ra\) before offsets. Put
\[
   B=240qRa+\begin{cases}0&s=1,\\(31+q-p)a&s>1.\end{cases}
\]
The lowest line at \(-B\) is negative and the distance to the next line is at least \(P\), by the expansion in [the endpoint proof](DIVISOR_TEST.md).

* If \(c'-d>-B+2P\), take \(z=-B\). Its reflection is above \(2P\). Thus the left side of (3) equals \(-v_SN^2+O(1)\).
* Otherwise use the two negative exponents \(z_j=(-b_j+j)a\) at \(j=p-3,p-2\). Here \(p\ge5\), so the partners are at distance at least \(2P/5\), and the exponents are isolated at the scale \(2N\). Both are below \(-100P\). Since \(j\le q-2\), their reflections satisfy
\[
            z'_j\le -224qRa-2Ra+2P.
\]
Every level with \(t\le14\) is at least \(-224qRa-wa\), and \(2R-2p-w>p\). Only positive lines with \(t=15\) could offset these negative contributions. But the two reflected arguments have distance \((R-1)a\), while distinct positive lines there have separation at least \((15R-2w)a\). One positive line cannot be within \(2N\) of both, and two distinct positive lines cannot be that close to the two respective arguments. At one of the arguments the left side of (3) is thus at most \(-v_SN^2+O(1)\).

In both cases (3) gives (1). This argument uses neither the number of rows as a fixed parameter nor any boundedness of the rank-five output of the modification. [Check 301](receipts/301_reflected_divisor.json) tests the signs and all three locations by expansion and checks the arbitrary real center estimate.
