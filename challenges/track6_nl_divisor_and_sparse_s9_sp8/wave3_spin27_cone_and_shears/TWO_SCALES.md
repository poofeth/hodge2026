# Two different Koszul scales must satisfy an integer relation

In the [cohomology argument](COHOMOLOGY_WINDOW.md) one could use a different positive Koszul expansion on each of the two unknown bundles. We prove a necessary condition for this version of the monad too.

Use \(H=\Theta^e,\ e>12t\) very ample on the central fourfold. Fix the output character \(5+bZ,\ b>0\). For a bundle \(D\) write
\[
       P(T)=1-(1-T)^5,\qquad
       P(T^a)D=5D(a)-10D(2a)+10D(3a)-5D(4a)+D(5a).
\]
The operation is the identity in algebraic K-theory on the whole joined family. Take positive integers \(a,c\), possibly different. Collect the two signs in
\[
                 E-F=P(T^a)D_+-P(T^c)D_-
\]
as **direct sums**, putting the positive summands in \(E\). Extra identical summands on the two sides are harmless. Consider a monad
\[
                 A\longrightarrow E\oplus B_0
                            \longrightarrow F\oplus C_0               \tag{1}
\]
of the type in the cohomology argument. Allow \(A,B_0,C_0\) any successive extensions of flat lines, in arbitrary ranks with \(\mathrm{rk}(B_0)-\mathrm{rk}(A)-\mathrm{rk}(C_0)=5\). The relative monads under test must have product zero over \(S_h\). We only need its central consequence.

**For any uniform upper bound on the maximal slope of the output, the possible pairs \((a,c)\) lie in a finite union of lines**
\[
                      xa+yc=k,\qquad x,y,k\in\mathbb Z,\quad
                                       (x,y)\ne(0,0).                 \tag{2}
\]
In particular, for a sequence escaping every finite union of these lines, maximal slopes tend to infinity. Examples include \(a,c\to\infty\) with irrational limiting ratio, or \(a\to\infty,\ c=a+\lfloor\sqrt a\rfloor\). No bounds on either input, on their ranks, or on the discrepancy of their individual cohomologies are assumed. The proof gives a further necessary divisibility test on rays. It does not show sufficiency on the exceptional lines. Equal growing scales are excluded already by [the one-scale proof](COHOMOLOGY_WINDOW.md).

## A fixed polynomial must belong to a varying integral ideal

Let \(V\) be the output and \(W\) the kernel of the last map. For each monad choose a flat twist \(L\) such that all the given flat factors of \(A,B_0,C_0\) become nontrivial after twisting by \(L\). Their cohomology then vanishes through degree three at twist zero by the Koszul restriction from the product. In strictly positive twists all positive cohomology vanishes by Kodaira, and in strictly negative twists all cohomology through degree three vanishes by duality. The same statements hold for their extensions. In particular their first and second groups always vanish, and their numbers of sections equal their ranks times \(h^0(L(n))\) for all \(n\). Here take \(L\) itself nontrivial too.

Put \(f(n)=h^0(E L(n))-h^0(F L(n))\). The two exact sequences in the cohomology proof give
\[
          f(n)=h^0(V L(n))-5h^0(L(n))-\delta_n,\qquad
                       0\le\delta_n\le h^1(V L(n)).                    \tag{3}
\]
Indeed the error is the dimension of the image in \(H^1(W L(n))\), which is isomorphic to \(H^1(V L(n))\). This is the reason multiplicities in the three flat terms cost no uniform bound.

Under the assumed slope bound the \(V\)'s and their flat twists are bounded. Thus \(f\) is zero uniformly far to the left and equals the fixed index polynomial (4) of [the cohomology calculation](COHOMOLOGY_WINDOW.md) uniformly far to the right. It takes only finitely many integer values at each other index. Consequently the Laurent polynomials
\[
                    B(z)=(1-z)^3\sum_n f(n)z^n
\]
form a finite set, with fixed
\[
                    B(1)=-384\, b\,14!\,t^{12} e^2\ne0 .             \tag{4}
\]
This is twice the leading coefficient of the quadratic tail.

For any single input \(D\), its series \(\sum h^0(DL(n))z^n\) becomes an integral Laurent polynomial on multiplying by \((1-z)^5\), by the quartic Hilbert polynomial and eventual vanishing on the two ends. Shifts by \(j\) act by \(z^{-j}\). Thus \((1-z)^2B(z)\) belongs to the Laurent ideal of \(P(z^{-a}),P(z^{-c})\). The factor \(1-z\) is a unit modulo that ideal since \(P(1)=1\). Change variables to \(T=z^{-1}\) and clear negative exponents of \(B(T^{-1})\) by a monomial. We have proved that one of finitely many fixed nonzero polynomials \(D(T)\in\mathbb Z[T]\) satisfies
\[
       D\in (G(T^a),G(T^c))\ \subset\mathbb Z[T,T^{-1}],\qquad
           G(T)=T^4-5T^3+10T^2-10T+5, \quad D(1)=B(1),                 \tag{5}
\]
using \(P(T)=TG(T)\). In what follows \(D\) denotes this polynomial alone. Replacing the integral ideal by the one over \(\mathbb Q\) would discard essential information.

## Arithmetic of two evaluations

Write \(a=gp,\ c=gq,\ g=\gcd(a,c)\). Bounded \(p+q\) already gives finitely many lines \(qa-pc=0\), so assume \(p+q\) large and \(p\ne q\). Use \(\zeta=e^{2\pi i/5}\), \(\mathcal O=\mathbb Z[\zeta]\), and
\[
           \alpha=1-\zeta,\qquad \beta=1-\zeta^{\pm2}.
\]
Both are roots of \(G\). They are units after inverting five. Indeed the four conjugates of \(\alpha\) have product five, and all their ratios are units even before inversion. This follows from the geometric sums for \((1-\zeta^i)/(1-\zeta)\) and the inverse sums using the inverse exponent modulo five. In particular \(5\) is a unit times \(\alpha^4\).

Choose the sign of \(\beta\) so that the two terms in \(\beta^p-\alpha^q\) have distinct arguments in every embedding. In units of \(\pi/10\), for the embeddings \(\zeta\mapsto\zeta,\zeta^2\) the argument pairs of \((\alpha,\beta)\) for the plus sign are \((-3,-1),(-1,3)\). Taking the minus sign reverses the second coordinates. The other two embeddings are conjugate. Thus the plus sign fails only for \(p=3q\) or \(3p=-q\) modulo 20, and the minus sign only for \(p=-3q\) or \(3p=q\). Simultaneous failure would force \(5\mid p,q\), by reducing each of the four combinations modulo five. A difference of arguments by at least \(\pi/10\) in circular distance gives a difference of numbers in modulus at least \(1/5\) times the larger modulus, by projection or the cosine rule.

Set \(m=\min(p,q)\) and
\[
                      d=(\beta^p-\alpha^q)/\alpha^m.
\]
Then \(d\in\mathcal O\) and is a unit modulo \(\alpha\) since \(p\ne q\). In particular \(\mathcal R=\mathcal O/(d)\) still has five invertible. Its size is the absolute value of the field norm of \(d\), by the determinant of multiplication on the rank-four lattice. Write \(A=|1-\zeta|,\ B=|1-\zeta^2|\). The two embeddings exchange the moduli, \(AB=\sqrt5,\ B/A=(1+\sqrt5)/2\). Hence
\[
 \begin{split}
   |\operatorname{Norm}(d)|
       &\ge 5^{-4} B^{2(p+q)}/5^m\\
       &\ge 5^{-4}(B/A)^{p+q}>5^{-4}(3/2)^{p+q}.                       \tag{6}
 \end{split}
\]
Here one large factor \(B^p\) and one \(B^q\) occur in the two embeddings, and again in the conjugates.

In \(\mathcal R\) let \(\omega=\alpha^i\beta^j\) for \(pi+qj=1\). The equality \(\beta^p=\alpha^q\) gives \(\omega^p=\alpha,\ \omega^q=\beta\). In the free rank-\(g\) algebra
\[
                        \mathcal R[T]/(T^g-\omega)
\]
the class of \(T\) is a unit satisfying both equations in (5). Thus \(D(T)=0\) in this algebra. If \(g>\deg D\), every coefficient of \(D\) would be zero in \(\mathcal R\). Each nonzero integer coefficient \(n\) would then satisfy \(|\operatorname{Norm}(d)|\le|n|^4\), impossible by (6) for sufficiently large \(p+q\). We may assume \(g\) is bounded.

There is a useful independent consequence for a **fixed** ray \(p,q\), \(p\ne q\), and unbounded \(g\). In this case the same argument forces \(d\mid B(1)\) in \(\mathcal O\). Test both signs, or any other pair of conjugates with \(d\) defined in the same way. For example any prime factor of \(|\operatorname{Norm}(d)|\) missing from \(384 b\,14!\,t^{12}e^2\) rules out that ray at unbounded \(g\).

## A short integer combination

Put \(L_0=\max(p,q)\). There are nonzero pairs \((x,y)\) with
\[
           |x|+|y|=O(\sqrt{L_0}),\qquad 0< k=ax+cy=O(\sqrt{L_0})
                                                                         \tag{7}
\]
when \(g\) is bounded. For example for \(q=L_0\), use the residues of \(ip\) modulo \(q\) for \(0\le i\le\lceil\sqrt q\rceil\). Two are within \(\sqrt q\) by sorting. They are distinct for large \(q\). Subtract the corresponding multiples and change sign if needed. The other order is identical after interchange.

In the preceding algebra we have \(T^k=\alpha^x\beta^y\). Put \(m'=|x|+|y|\) and take the ordinary polynomial resultant
\[
             \rho=\operatorname{Res}_T
                    \big(D(T),\,5^{m'}(T^k-\alpha^x\beta^y)\big)
                                \in\mathcal O .
\]
Indeed the powers of five clear the negative exponents. The determinant identity for the resultant writes it in the ideal of the two polynomials by the adjugate of the Sylvester matrix. Thus \(\rho\) is zero in \(\mathcal R\), since the free extension contains \(\mathcal R\) injectively. If nonzero its absolute norm is at least \(|\operatorname{Norm}(d)|\).

But in every embedding the resultant has size at most \(\exp(O_D(k+m'+1))\). This follows directly by evaluating the second polynomial on the fixed list of complex roots of \(D\), multiplying by the leading coefficient of \(D\) to the power \(k\). It holds for constant \(D\) as well. Equations (6) and (7) force \(\rho=0\) in characteristic zero for large \(L_0\). So one of the finitely many nonzero complex roots \(\eta\) of \(D\) satisfies
\[
                             \eta^k=\alpha^x\beta^y .                  \tag{8}
\]

For each fixed sign and root, the triples \(x,y,k\) with \(k>0\) satisfying (8) are proportional. Indeed compare two of the equations by raising each to the other's exponent \(k\). The two numbers \(\alpha,\beta\) are multiplicatively independent. Their log absolute values in the two embeddings give the invertible matrix with diagonal entries \(\log A\) and off-diagonal entries \(\log B\), since \(B>A>1\). Thus \(x/k,y/k\) are fixed. All the corresponding pairs \((a,c)\) lie on one line (2). This proves the assertion.

[Check 166](receipts/166_scales.json) works in the four-dimensional integral ring. It tests every relevant residue pair modulo 20, the reduction to two powers in the finite quotient, the lower norm bound and the short combination. It gives prime divisors for specific fixed rays. Those divisibility tests depend on the unknown multiplier \(b\). No numerical value of that multiplier is presumed.
