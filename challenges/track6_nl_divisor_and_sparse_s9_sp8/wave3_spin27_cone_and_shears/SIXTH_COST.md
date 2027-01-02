# Sharp dimension bounds and a shorter cohomology window

Let \(V\) be **any** central bundle of rank five and character \(5+bZ|_X\) with the original fixed \(b>0\). Use the flag, very ample \(H=\Theta^e\), \(h=\int_X c_1(H)^4\), \(q,U_i,P_i\) from [the window proof](COHOMOLOGY_WINDOW.md), and \(M=\mu_{\max,H}(V)\). For the dual take \(G'=G^\vee\otimes K_X\). The two choices \(G=V,V^\vee\otimes K_X\) are exchanged by this operation.

We have the uniform estimates
\[
 \begin{split}
       \sup_{j\le0}h^1(X,G(j)),\qquad
       \sup_{j\in\mathbb Z}h^2(X,G(j))
                      &\ =\ O((1+M)^6),\\
       h^2(X,G(j))&=0
                      \quad\text{when }|j|\ge C(1+M)^4 .
 \end{split}                                                          \tag{1}
\]
Both powers six are sharp by [the exact profiles](FIVE_PROFILE.md) with the prescribed integral class, even over the joined bases. For the vanishing threshold that construction gives a quadratic lower order. The fourth power is an improvement over the fifth power in the earlier window. The later [quadratic cutoff](QUADRATIC_WINDOW.md) attains the sharp power there.

The earlier proof also gives \(h^1(X,G(j))=0\) when \(j\le-C(1+M)^2\). This quadratic order is sharp by the two nonsplit ends in [the rank-five construction](FIVE_SHARP.md). Together these estimates apply to **both** signs of first cohomology after dualizing the bundle and absorbing the fixed canonical twist.

## Numerical constants from a surface

Set
\[
 \begin{split}
      B&=2U_2(q+2)+\max_{\substack{G\\|j|\le q+2}}|P_2(G,j)|,\\
      m&=q+B+4,\qquad J=2mB,\qquad N=m+J+2 .
 \end{split}
\]
These have orders \(O((1+M)^2),O((1+M)^2),O((1+M)^4),O((1+M)^4)\), respectively. Here \(J\) bounds a **sum** over the whole surface cohomology table.

Indeed on the surface \(S\) of the flag the section estimate, surface duality with \(G'(2-j)\), and Riemann-Roch give
\[
                b_G(j)=h^1(S,G(j))\le B,\qquad |j|\le q .
\]
For \(j\ge q\) the first cohomology decreases strictly while positive, by the [pencil argument](VANISHING.md). In the negative tail use the identity \(b_G(j)=b_{G'}(2-j)\). We get
\[
             b_G(j)=0\quad(|j|\ge m-1),\qquad
             \sum_j b_G(j)\le J .                                     \tag{2}
\]

## The two summations

On the threefold \(Y\), the restriction exact sequence gives
\[
  h^1(Y,G(j))\le \sum_{i\le j} b_G(i),\qquad
  h^2(Y,G(j))\le \sum_{i>j} b_G(i).                                    \tag{3}
\]
For the first sum start at sufficiently negative twists using duality and Serre vanishing. For the second start at sufficiently positive twists. Thus both numbers are at most \(J\) everywhere. At \(j\ge m\) the first decreases strictly while positive by the three-section argument of [the earlier window](COHOMOLOGY_WINDOW.md), so it vanishes at \(j\ge m+J\). This is the improvement. Estimating its size by subtracting two cubic polynomials with unequal quadratic coefficients loses a factor \(1+M\).

On the fourfold, repeat the first sum at \(j\le0\) to obtain
\[
                    h^1(X,G(j))\le (m+j)_+ J .
\]
The third cohomology at zero has the same bound by duality. Hence
\[
             h^2(X,G)\le |\chi(X,G)|+2mJ
\]
by the Euler equality and nonnegativity of the outside terms. The Euler characteristic here is fixed. For \(j>0\), add the second cohomology numbers on \(Y\) from 1 through \(j\). By (2) and (3) they contribute at most \(mJ\) altogether. For \(j<0\) use \(G'\). This proves the two dimension assertions, including the bound \( |\chi(X,G)|+3mJ\) for all the middle degrees.

For \(j\ge N\), the first cohomology on \(Y\) vanishes at \(j+1\) and later. Thus \(H^2(X,G(j))\) injects into all later twists and must vanish. The negative statement follows by duality. This also gives the improved twist width \(u-l<2N\) in (1) and (2) of [the earlier monad proof](COHOMOLOGY_WINDOW.md) by its two recurrences, with the same hypotheses on the pairs and extra terms. The [negative first-cohomology bound](DEFECT.md) and its dual retain the smaller quadratic order.

[Check 285](receipts/285_sixth_cost.json) tests both indexed summations, the change of direction for Serre duality, the power estimates and the role of the Euler term.
