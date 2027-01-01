# One divisor cannot bound the interleaved sequence

Let \(E\) be the output of [the rank-five construction](INTERLEAVE.md), with the displayed polar terms and any allowed injection. The two original bundles \(D_\pm\), their common rank \(s\) and the scale can all vary. Keep the fourfold and the character \(5+bZ|_X\) fixed. Take the twists sufficiently large for the given pair, in the sense below. Suppose the largest positive exponent tends to infinity.

Apply one elementary modification as in [the divisor calculation](DIVISOR.md), allowing an arbitrary polar divisor, quotient, and normalizing twist at each step. If the resulting bundles \(V\) have the same character, then
\[
                           \mu_{\max}(V)\longrightarrow\infty .
\]
This conclusion includes modifications defined over the whole joined scheme whose central data satisfy these conditions. It already follows at the center. It applies to a single change with locally free quotient on the divisor. A succession of changes with arbitrary intermediate characters is a different problem.

## The two ends of the list

Use units of \(\Theta\), so \(a\) here includes the factor \(e\) from \(H=e\theta\). Write \(0\to T\to G\to E\to0\) for the presentation. Put
\[
 p=4+s,\qquad q'=2p-5,\qquad w=p+31+s,\qquad B=(2w+1)16q'.
\]
The terms of greatest exponent are \(\Theta^{pa},\Theta^{(p-1)a}\), each once in \(G\). There are no positive exponents in \(T\). At the other end there is one line \(\Theta^{-La}\) in \(T\). All the other terms have exponent at least \((-L+c)a\), where
\[
 \begin{array}{c|cc}
  &L&c\\ \hline
  s=1 & 15B & p\\
  s>1 & 15B+31+q'-p &31+q'-p .
 \end{array}
\]
Indeed the last pair comes from using all four factors of \(F_{q'}\) in (3) of the rank formula. Their sign is positive. The nearest term is its paired target. In particular \(c\ge5,\ L-c>p+31\).

For the proof assume that for each of \(D_\pm,D_\pm^\vee\), every flat twist followed by twist \(-n\) has no cohomology in degrees zero through three for \(n\ge(p-1)a\). For any fixed pair this is available by duality and uniform Serre vanishing over the Picard variety. This states the dependence on the original pair explicitly. We use pure polar lines as in the displayed construction. The maps can be special.

Suppose an infinite subsequence of modifications has bounded maximal slope. By [boundedness at fixed polynomial](CURVE.md) all the \(V\)'s in this subsequence belong to a bounded family. Keep one quotient rank occurring infinitely often. Ranks one and four are excluded by (3) of the divisor calculation. For the other two ranks write \(m=2u\) for the normalized exponent after any necessary duality. Formula (5) there holds for all sufficiently large \(k\) with a uniform cutoff.

## Quotient rank two

At the positive end with \(R\) any flat line, the presentation gives
\[
 h^0(E\otimes R(-k))=
 \begin{cases}
  0 & k>pa,\\
  h^0(R)& k=pa,\\
  h^0(R(a))+h^0(R)& k=(p-1)a .
 \end{cases}                                                        \tag{1}
\]
In fact \(H^0,H^1\) of the twisted source vanish, and only the displayed targets can contribute sections. For negative powers of polar lines use duality and Kodaira vanishing, with arbitrary flat twists.

At the opposite end use \(0\to E^\vee\to G^\vee\to T^\vee\to0\). For \(n\ge(L-1)a\) the twisted \(G^\vee\) has no cohomology in degrees zero and one. The last line is alone in \(T^\vee\) at these powers. Thus
\[
          h^1(E^\vee\otimes R'(-n))
                         =h^0(R'(La-n)) .                            \tag{2}
\]
Here and below cohomology is on \(X\). The nonpolar terms have magnitudes at most \(31a\) before duality and the extra twists.

The necessary symmetry identifies (1) with (2) for \(n=k+m\) and \(R'=R\otimes R_0\), with a fixed flat line \(R_0\) for each modification. If \(pa\ne La-m\), take \(k\) equal to the larger of those two integers. The larger endpoint is in the uniform range. Exactly one side can be nonzero and we can choose the flat twist to make it one. Consequently
\[
                                 m=(L-p)a .
\]
At \(k=pa\) take \(R=\mathcal O\). Then \(h^0(R_0)=1\), so \(R_0\) is trivial. At \(k=(p-1)a\), still in the uniform range eventually, the two values are now
\[
                           h^0(\Theta^a)+1,\qquad h^0(\Theta^a).
\]
The difference by one proves the contradiction. No asymptotic estimate of the large common term is needed.

## Quotient rank three

Use the rank-two symmetry after switching to \(E^\vee,V^\vee\). Take degree \(j=1\) in that symmetry, \(k=La\) and trivial flat twist on the left. By (2) the left side is one. The right side is \(h^2(E\otimes R'(-La-m))\), which is zero. In the presentation all targets at that twist have vanishing second cohomology and all sources have vanishing third cohomology. This proves the last case.

The contradiction on every bounded subsequence gives the asserted divergence. The same two tests work on other two-term presentations whenever (1), (2) and the high negative second-cohomology vanishing hold. Presentations with different behavior at the two ends are not covered.

[Check 132](receipts/132_divisor_test.json) expands the signed polynomials independently. For \(s=17\) the forced value of \(m/a\) is \(1\,234\,346\). In the numerical example \(t=3,a=48\) the two counts are \(397\,899\,224\,773\,352\,202\,700\,801\) and exactly one less. Removing the second positive line would conceal the discrepancy and change the class. Other tests move the endpoints apart in both directions.
