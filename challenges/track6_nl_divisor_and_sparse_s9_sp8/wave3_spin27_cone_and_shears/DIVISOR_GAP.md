# A fixed divisor in the rank-four test

The [interleaved bundles](INTERLEAVE.md) give rank-four quotients of the required integral class whose sections already span at the generic point. This falls short of [the five-section criterion](FIVE_SECTIONS.md). A common divisor of failure persists for every fixed generating twist as the scale increases. There is a general lower bound on its degree.

## An ordered presentation

Measure degrees in units of \(H\). Suppose a bundle \(F\) of rank four has a two-term presentation
\[
                        0\to A\to B\to F\to0
\]
with integer levels \(i\) and blocks of degree \(i\) times rank at each level. The maps preserve the filtration by levels at least \(i\). Write \(m_i\) for the rank in \(B\) minus the rank in \(A\) there. Take \(u>0\) and assume
\[
         \sum_i m_i=4,\qquad \sum_i i^j m_i=-(-u)^j\quad (1\le j\le3).
                                                                    \tag{1}
\]
These are the polar moments for \(5+y_h|_X-H^{-u}\) when the other terms cancel separately. The interleaved construction has them through degree four.

Suppose that the sections being tested of \(F(k)\) lift to the part of \(B(k)\) of levels at least zero, and span generically. For all sections this follows from \(H^1(A(k))=0\) and no sections on the negative quotient of \(B(k)\), together with generic spanning. Put
\[
       p=\sum_{i>0}i m_i,\qquad m_2^+=\sum_{i>0}i^2m_i,\qquad
       m_3^+=\sum_{i>0}i^3m_i .
\]
If \(p>0\), the common divisor of the four-row determinants of these sections has degree at least a number \(D\) satisfying
\[
         D>3p,\qquad
         4D(u^3-a^3-m_3^+)\ \ge\ 3(u^2-a^2+m_2^+)^2,
         \qquad a=u-p-D\ge0.                                        \tag{2}
\]
In particular none of these presentations gives five sections with only codimension-two failure.

## Obtaining the divisor

Define two functions on \(x>0\), ignoring their values at the finitely many jumps,
\[
                    v(x)=\sum_{i>x}m_i,\qquad
                    w(x)=-\sum_{i<-x}m_i .
\]
The upper injection gives \(v\ge0\). Projecting \(A\) and the lifted sections onto lower levels gives \(w\ge0\), since the projected map of lower terms must be generically surjective. These are integers. Let \(g\ge0\) be the start of the first open interval on which \(w=0\). Put
\[
                      a=\int_0^g w,\qquad D=\int_g^\infty w .
\]
We have \(g\le a\). On the first gap the lower bundles have equal rank. The lower map between them is a generic isomorphism, with determinant of degree
\(\sum_{i<-g} i m_i=D\). For the open interval the terms at \(-g\) are excluded from this sum.

Append four lifting columns as a map \(\mathcal O(-k)^4\to B\). Together with the columns of \(A\) they give a square map whose determinant is the determinant of the four sections, under the determinant isomorphism. The lower square is a diagonal block since all appended columns and the upper terms map to the upper part. Hence the lower determinant divides every such determinant. This reasoning includes sections that are dependent at the generic point.

## The moment bound

Integrate the two step functions. By (1),
\[
 \int_0^\infty v=p,\quad
 \int_0^\infty w=u-p,\quad
 2\int_0^\infty xw=u^2+m_2^+,\quad
 3\int_0^\infty x^2w=u^3-m_3^+.
\]
Here \(m_2^+=2\int xv>0,\ m_3^+=3\int x^2v>0\) since \(p>0\). Equivalently the measure of density \(w(x)\) at \(x>0\) and \(v(-x)\) at \(x<0\) has the mass and first two moments of the uniform length measure on \([0,u]\).

For every \(c\ge a\) the contribution of \(w\) on \([0,g]\) to the integral of \((c-x)^2\) is at least its uniform integral on \([0,a]\). Indeed \(w\ge1\) up to \(g\), and its excess mass \(a-g\) is no further right than \(g\). Drop the remaining nonnegative contribution of \(w\). The negative half-line still contributes \(p c^2+c m_2^++m_3^+/3\). Therefore
\[
                    Dc^2-(u^2-a^2+m_2^+)c
                               +(u^3-a^3-m_3^+)/3\ge0 .
\]
We must have \(D>0\). The minimum is attained at \(c=(u^2-a^2+m_2^+)/(2D)\ge (u+a)/2\). This proves the quadratic bound in (2). Dropping the two strictly positive upper moments gives
\[
                (u-a)^3>4p(u^2+ua+a^2)\ge4p(u-a)^2 ,
\]
so \(D=u-a-p>3p\).

## Applying the result at every joined order

Choose an interleaved rank-five bundle \(V\), using a presentation with both original determinants trivial, for example a previous representative and five trivial lines. Write \(s\) for their common rank and \(z\) for the interleaving scale. For \(u\) sufficiently far beyond the last negative exponent, append one column \(H^{-u}\to B\) and let \(F\) be the rank-four cokernel. This can be done on the entire joined scheme. The prefix rank condition remains at least four after every source, including this last one. The parameter count of the earlier proof gives an everywhere injective bundle map and \(F\) has class \(5+y_h|_X-H^{-u}\).

The original nonnegative part has net rank \(s+4-s=4\). Its quotient \(G\) is a rank-four bundle, generated on the center since its targets are positive lines. The remaining negative terms now form a square map. At a fixed general point this square can be made invertible. In decreasing order every source has at least its cumulative rank of earlier negative targets, by subtracting the initial four from the full prefix inequality. Independent evaluations from each source to those targets give the required matching. This is an open condition compatible with the preceding open condition on the full map. Thus \(G\to F\) is a generic isomorphism.

For each fixed \(k\ge0\) and sufficiently large scale the two negative terms twisted by \(k\) have vanishing sections and first cohomology. In choosing the scales along the tower one can require the vanishings for \(0\le k\le h\), by duality and Serre vanishing for the finite list at that order. Thus every section of \(F(k)\) comes from \(G(k)\), by the resolution of their quotient. This uses vanishing for the negative terms only. It does not require vanishing of the first cohomology of the unknown zero-level source. The common divisor is **exactly** the determinant of \(G\to F\), since \(G(k)\) is generated. Here
\[
                 p=\tfrac12(s+4)(s+5)z,\qquad
                 g=a=0,\qquad D=u-p.
\]
For \(s=17\), in units of the scale, one can take \(u/z=1\,234\,368\). Then \(p/z=231\) and \(D/z=1\,234\,137\). The extra unit of separation from the last twist suffices once the scale is sufficiently large. Taking \(u\) even further away only increases the divisor degree.

## What happens in a three-term monad

For \(A\to B\to C\) with zero composition, let \(m_i\) now count \(B-A-C\). Assume (1), \(p>0\), \(v,w\ge0\), and that the sections lift into the nonnegative kernel in \(B(k)\). Suppose at the first gap the upper part of \(\beta:B\to C\) is generically onto. Then the lower complex \(A_-\to B_-\to C_-\) has surjective last map, and \(A_-\to\ker\beta_-\) is a generic isomorphism. In fact the lower kernel lifts generically to \(\ker\beta\) by the condition on \(\beta_+\). The lifted sections span modulo \(A\) and project to zero below. The determinant of this lower map has degree \(D\) as before.

If the sections span in codimension one, the upper map \(\beta_+\) must have a **divisor of failure of degree \(D\)**. Locally at each prime divisor choose four spanning sections. Append them to the upper source as before. The total complex is exact there, since the sections form a basis modulo \(A\). In the exact sequence of complexes the lower middle cohomology is consequently isomorphic to the upper last cokernel. Their lengths over the local discrete valuation ring agree, and the former is the vanishing order of the lower determinant. This proves the assertion. A map \(\beta_+\) which remains onto in codimension one cannot work in this case. This argument does not assume nonnegativity of the two step functions for arbitrary monads, nor generic surjectivity of all upper blocks.

[Check 147](receipts/147_divisor_gap.json) recomputes the interleaved powers, determinant degree and minimum quadratic value. It also tests 1,080 signed disjoint fourth differences, 810 with \(a>0\), and rejects overlapping intervals with a negative intermediate rank even when all four moments hold.
