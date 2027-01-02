# The dual first cohomology obstructs ranks three and four

Use the assumptions, notation and twist separation of [the two smaller ranks](REFLECTED_DIVISOR.md). Let the quotient now have rank \(l=3\) or 4, still locally free on \(D\) with determinant of class \(c\theta|_D\). For rank three assume here
\[
                           d-c\le 4P .                                \tag{1}
\]
For rank four impose no such condition. Then
\[
                      \boxed{\quad D(U)\ge C_1 P^{3/2} .\quad}         \tag{2}
\]
The constant is positive independent of the input pair and its rank. For rank three with \(d-c>4P\) the [alternating-matrix argument](ALTERNATING_DIVISOR.md) gives a quadratic bound under a further sufficient twist separation. Together with [the two smaller ranks](REFLECTED_DIVISOR.md) this treats every nontrivial quotient rank. Here neither smoothness of the modifying divisor nor equality of the full characters is assumed.

## A large group at the last negative term

Use \(0\to T\to G\to E\to0\) for the interleaved presentation. The lowest exponent \(-B\) belongs to a source, and every other exponent is at least \(-B+P\) by [the end calculation](DIVISOR_TEST.md). In particular \(B>100P\). Put
\[
     K=\ker(E|_D\to Q),\qquad J=U^\vee(-D),\qquad R=K^\vee .
\]
Use of \(R\) here denotes a bundle. The local diagonal form gives
\[
               0\to J\to E^\vee\to i_* R\to0,\qquad
          \operatorname{rk}R=5-l,\quad c_1(R)=c\theta|_D .           \tag{3}
\]
We have \(D(J)=D(U)\). Assume for contradiction a sequence on which \(D(U)=o(P^{3/2})\). The proof also gives bounds with constants by using the resulting inequalities in (5) below.

Take a sufficiently general flag \(X\supset Y\supset S\) as in [the surface estimate](SURFACE_PROFILE.md) and set
\[
                t=-B+\lfloor P/2\rfloor .
\]
Restriction to the smooth threefold \(Y\) and its surface \(S\) is exact, including (3) since the cuts are regular on \(D\). In the dual presentation \(G^\vee(t)|_Y\) has no sections. For its unknown terms use the separation hypothesis, the exponents of magnitude at most \(31a\), and \(B>100P\). But \(T^\vee(t)|_Y\) contains the line of exponent \(\lfloor P/2\rfloor\). Thus for some constant \(C_2>0\),
\[
             h^1(Y,E^\vee(t))\ge
               h^0(Y,\Theta^{\lfloor P/2\rfloor})\ge C_2P^3 .         \tag{4}
\]
Only one source contributes to this lower bound. It applies with an arbitrary flat twist also by the same Hilbert leading term and vanishing.

Both ends of (3) are subject to bounds from the surface. In fact
\[
                   \mu_{\max}(J)\le B-3P/4+o(P),\qquad
                   \mu_{\max}(U)\le 2P+o(P).
\]
For the first, \(J\to E^\vee\to G^\vee\) is injective on \(S\), and \(G^\vee(-B+\lfloor3P/4\rfloor)|_S\) has no sections. For the second \(U\) injects into \(E\) and \(E(-2P)|_S\) has no sections by the vanishing of first cohomology of the sources and of sections of the targets. The polar terms here have the required strict signs for large \(P\). For the other blocks pass the assumed vanishings to \(S\) by the Koszul sequence. Apply the first line of (1) of [the surface estimate](SURFACE_PROFILE.md) at these two twists. The error in a slope is \(O(\sqrt{1+D(U)})=o(P)\). In particular \(h^1(Y,J(t))=O((1+D(U))^2)\) by the negative bound there.

## The other end of the exact sequence

For \(l=4\) the last term in (3) on \(Y\) comes from a line on the Cartier surface \(D_Y=D|_Y\) extending as a polar line with possible flat twist from \(X\), by [the Picard calculation](DIVISOR.md). Its first cohomology after every twist is bounded by a fixed constant. Indeed use the restriction sequence for the two line powers on \(Y\). The first and second cohomology of these lines vanish outside a fixed interval by duality and Kodaira vanishing. On the interval the dimensions are uniformly bounded by semicontinuity in the flat factors and boundedness of the smooth cuts.

For \(l=3\), first observe that \(c\le 10P\) eventually under (1). The normalized second character and the mean slope give
\[
    \gamma(U)=-\delta+3d^2/2-dc,\qquad
    D(U)\ge \delta+dc-3d^2/5,\qquad \delta=8b/5 .
\]
If \(d\ge P/4\), then \(c\le 3d/5+o(P)\), so (1) gives \(d\le10P+o(P)\) and the claim. If \(d<P/4\) and \(c>0\), the line of degree \(P\) in \(E\) gives a line of degree \(P-d\) in \(U\) via \(E(-D)\subset U\). Thus \(D(U)\ge(P-d)^2/2-3d^2/2\) is already of quadratic order. The case \(c\le0\) needs no upper bound.

Use duality on the possibly nonreduced Cartier surface \(D_Y\), with \(K_Y\equiv k_Y\theta\). The rank-two determinant formula gives
\[
             h^1(D_Y,R(t))=h^1(D_Y,R(k_Y+d-c-t))
\]
with the indicated change in flat factor understood. In (3) twisted by \(t'=k_Y+d-c-t\) on \(Y\), the middle bundle has zero first cohomology. Indeed \(t'\ge B-11P\) and the two terms \(G^\vee,T^\vee\) in the dual resolution have vanishing higher cohomology on \(Y\) by the large positive twists. Thus
\[
     h^1(D_Y,R(t))\le h^2(Y,J(t'))=h^1(Y,U(t+c))
                                  =O((1+D(U))^2).
\]
The equality uses threefold duality with \(J=U^\vee(-D)\). The bound follows because \(t+c<-3P\) and \(\mu_{\max}(U)\le2P+o(P)\).

Returning to (3) at the original twist, both ranks now give
\[
              C_2P^3\le h^1(Y,E^\vee(t))\le C_3(1+D(U))^2,            \tag{5}
\]
a contradiction on the proposed sequence. If there were no uniform positive constant in (2), a sequence with ratio tending to zero could be chosen. This proves the result.

`Check 302` tests the ranks, the reflected twist and the cubic growth, including omission of the conormal shift.
