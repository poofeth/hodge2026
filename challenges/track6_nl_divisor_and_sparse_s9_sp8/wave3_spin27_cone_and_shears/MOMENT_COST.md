# Correcting four polar moments at fixed rank

Work on the fourfold \(X\) over any one of the local Noetherian bases in [the rank reduction](INTERLEAVE.md). Write \(L\) for a relatively very ample fixed polar line, \(L_j=L^j\), and \(V\) for **any** rank-five bundle. A finite signed list of integral powers of \(L\) of total rank zero gives a class
\[
                   P(L)=\sum n_j L_j,\qquad \sum n_j=0 .
\]
Write \(m_i=\sum n_j j^i\) for \(1\le i\le4\) and
\[
                     R=\max(1,|m_i|^{1/i}:1\le i\le4).
\]
There is a rank-five bundle \(E\) with
\[
         [E]=[V]+P(L)\qquad\text{in integral }K_0
\]
and with a generating twist at most \(C(A+R)\). Here \(A\ge1\) is any integer such that \(V(j)\) is generated on the center by sections over the full base for \(j\ge A\), and \(C\) is an absolute constant. In particular the cost is independent of the largest exponent in the signed list. If \(\det V=1\) then \(\det E=L_{m_1}\) and \(E^\vee\) has a generating twist of the same order. The possible use of a huge canceling list in the input is important for [the opposite-end construction](FIVE_SHARP.md).

## An ordered list

Use the coordinate \(z=1-L^{-1}\). The Koszul argument with five sections having no common zero gives \(z^5=0\) integrally, also on the whole nonreduced base. The first four coefficients of \(P((1-z)^{-1})\) are integers, bounded by \(C_i R^i\). Indeed
\`
       [z^i`^{-j}=j(j+1)\cdots(j+i-1)/i!
\]
for every integral \(j\). No denominators have to be inverted in the K-group.

Represent the successive coefficients in degrees \(k=1,2,3,4\), subtracting the previous contributions before each step. Use signed translates
\[
     \pm L_{-B}\prod_{\ell=0}^{k-1}(1-L_{-a^\ell w}),
       \qquad a=2,3,\quad w=1,2,4,\ldots .                            \tag{1}
\]
They start at coefficient \(k\) with value \(\pm a^{k(k-1)/2} w^k\). Thus to represent any integer \(c\) at this step, write \(c=2^e h_2+3^e h_3\) for \(e=k(k-1)/2\), using fixed Bezout coefficients multiplied by \(c\). Expand each \(|h_a|\) in base \(2^k\). For each digit take that many copies of (1) with \(w\) the corresponding power of two and sign from \(h_a\). When \(e=0\) use just \(h_2=c\). The sum of the \(w\)'s, with copies counted, is \(O(1+|c|^{1/k})\) by a geometric sum.

Place every block in its own interval of negative twists. Begin with \(B=A\), then use the next unused integer after the previous interval in order of decreasing twist. An interval uses at most \(1+w\sum_{\ell<k}a^\ell\) consecutive integers. At each step the required coefficient remains \(O((A+R)^k)\), and all the intervals together have length \(O(A+R)\). To check the induction, if the last exponent so far has absolute value \(T\), the coefficient at degree \(j\) contributed by a previous block of order \(k\le j\) has absolute value \(O_j(w^k(1+T)^{j-k})\). Take consecutive differences of the displayed binomial polynomial, or integrate its \(k\)-th derivative on the box of side lengths \(a^\ell w\). Since the sum of the widths is \(O(A+R)\), the sum of these estimates is \(O_j((A+R)^j)\). This proves the induction without a factor for the number of binary digits.

Within any one interval the exponents are distinct. In decreasing order they correspond to binary choices of the \(k\) powers read as digits in base \(a\). Adjacent pairs in this order have opposite signs, since they differ by inclusion of the least power. Every initial partial sum therefore lies between \(-1\) and \(1\), and each interval has sum zero.

## Taking the quotient

Put the positive entries in \(B'\), add \(V\) there at level zero, and put the negative entries in \(A'\). Map each source to all strictly higher targets. All these evaluations are available over the full base by the choice of \(A\) and generation of the positive powers. At each source, the cumulative excess of target rank after including this source is at least four, since it started at five. The [subbundle argument](INTERLEAVE.md) applies. For a kernel vector with last nonzero source in the first \(j\) columns and at least \(j+4\) earlier rows, the projective vector varies in dimension at most \(j-1\), but vanishing gives at least \(j+4\) independent equations at that point. The union over the fourfold still has positive codimension in the parameter space. A general map thus gives an exact sequence of bundles
\[
                          0\to A'\to B'\to E\to0                       \tag{2}
\]
by properness over the local base. This proves the class and generation assertions. Use \(E^\vee=\Lambda^4 E\otimes(\det E)^{-1}\) for the dual.

One further detail will be useful. For fixed \(V\), the higher cohomology on the center of \(E^\vee(k)\) vanishes for
\[
                        k\ge 4T+|m_1|+A_0
\]
with \(A_0\) a fixed integer depending on \(V\) and \(L\). Indeed resolve \(\Lambda^4 E\) using the terms \(\operatorname{Sym}^j A'\otimes\Lambda^{4-j} B'\) of (2). The resolution is exact by local splitting and the Koszul complex in characteristic zero. Its terms are sums of fixed exterior powers of \(V\) with twists at least \(-4T\). Serre vanishing gives the assertion when \(\det V=1\). The same threshold gives surjectivity on central sections from the full base after twisting. One can use the resolution and lift the sections of \(\Lambda^4 B'\), or apply cohomology and base change. All subsequent uses have \(\det V=1\).

[Check 281](receipts/281_moment_cost.json) computes the actual signed lists for large cancellations, tests all four coefficients and the minimum row excess, and detects an omitted entry and a displaced exponent.
