# A determinant whose degree ignores the spread of slopes

Keep \(Z_n\), the \(n\)-th ideal power neighborhood of a smooth complete intersection surface in [the normal section count](NORMAL_RANK.md). Work on one principal period jet of any length. There are \(p\) normal equations of class \(L\). Let \(G\) be a rank \(r\) bundle with trivial determinant on \(Z_n\), and \(F\) its restriction to the reduced central surface \(S\). Use a finite flat projection \(\pi:S\to\mathbb P^2\) given by three sections of \(L\). Put
\[
           s=L^2|_S,\qquad K_S\equiv\kappa L,\qquad c=(\kappa+3)/2.
\]
In the applications \(c>0\). Let
\[
              a_1\ge\cdots\ge a_{sr}
\]
be the summand degrees of \(\pi_*F\) on a general line, and put
\[
   A=\bigoplus_{\nu=1}^{sr}\mathcal O_{\mathbb P^2}(a_\nu),
     \qquad \Delta=\chi(A)-\chi(F).
\]
Thus \(\Delta\) is an integer. It is nonnegative by the flag bounds below.

For \(1\le i\le r\) let \(b_i\) be the average of the \(i\)-th consecutive block of \(s\) degrees. Set
\[
  w=\left\lceil c+1+4\sqrt{(20r)^p\Delta/s}\right\rceil,\qquad
    t_i=w-\lfloor b_i\rfloor,\qquad
    m=\sum_i t_i,\qquad n_0=3m+4.                                     \tag{1}
\]
If \(n\ge n_0\), there is a map
\[
          \bigoplus L^{-t_i}\longrightarrow G|_{Z_{n_0}}
\]
whose determinant is nonzero on the **central thickness**, with all columns over the full period jet. The twists can have either sign and can be arbitrarily far apart. Indeed
\[
                 r(w+c)\le m<r(w+c+1)\le2rw ,
\]
since \(\sum b_i=-rc\) by Riemann-Roch. So \(m\) and \(n_0\) are \(O(1+\sqrt\Delta)\) for fixed geometry and rank. This applies also to a bundle given on separate powers of the equations by restriction. The [mixed frame calculation](MIXED_FRAME.md) uses precisely this sum.

## What it costs to miss the next vector

In every twist \(k\), the dimensions in degrees zero and two of \(\pi_*F(k)\) are individually bounded by those for \(A(k)\), by the hyperplane sequence as in [the plane argument](PLANE_DEFECT.md). The rank and first degree agree. Thus
\[
 \begin{split}
    h^1(S,F(k)) &\le \Delta,\\
    h^0(S,F(k)) &\ge \sum_{\nu=1}^{sr} C(a_\nu+k)-\Delta ,
       \qquad C(x)=\frac{(x+1)_+(x+2)_+}{2}.
 \end{split}                                                          \tag{2}
\]
Here \(u_+=\max(u,0)\). The function \(C\) is increasing and convex on the real line.

Let \(W\subset H^0(S,F(k))\) have generic rank less than \(i\) in the bundle on \(S\). The saturated subsheaf it generates has rank at most \(i-1\). Push that subsheaf to the plane. Its rank is at most \(s(i-1)\), and it still injects into \(\pi_*F(k)\) on a general line. An injection into a direct sum on a line bounds the \(j\)-th largest splitting degree by the \(j\)-th largest target degree. Otherwise the top \(j\) source summands would map into fewer than \(j\) target summands. Iterating restriction of sections to the line now gives
\[
                   \dim W\le\sum_{\nu\le s(i-1)} C(a_\nu+k).
\]
In particular by (2) and convexity on the next block,
\[
 \boxed{\quad \operatorname{codim} W\ge s C(b_i+k)-\Delta .\quad}      \tag{3}
\]
The projection counts the very large degrees **on both sides**. Estimating the whole rank-\((i-1)\) subsheaf by the largest degree alone would not give (3).

## Lifting each column

Restrict to \(Z_{n_0}\) from the outset. For each \(i\) use twist \(t_i\) separately in (3) of [the normal section count](NORMAL_RANK.md). The proof by connecting maps and the two-term Smith calculation works in every twist. Denote by \(W_{ij}\) the degree \(j\) leading terms of the reductions of sections lifting to the given jet. They lie in
\[
      H^0(S,F(t_i-j))\otimes\operatorname{Sym}^j K^p ,
         \qquad N_j=\binom{j+p-1}{p-1},
\]
where \(K\) is the residue field. The loss bound from (2) is
\[
                  \sum_{j<n_0}\operatorname{codim}W_{ij}
                                  \le\Delta\binom{n_0+p-1}p.          \tag{4}
\]

For each \(i\) there must be some \(0\le j_i\le\lfloor w/2\rfloor\) where \(W_{ij_i}\) has rank at least \(i\) over the function field of the surface with the \(p\) normal variables adjoined. Otherwise at every such \(j\) the \(i\)-minors vanish identically, so all evaluations at numerical normal directions have rank less than \(i\). Choose \(N_j\) evaluations forming a basis of the dual of the degree-\(j\) polynomials. The codimension is at least the sum of the corresponding deficits by (3). Since \(b_i+t_i-j\ge w/2\), this gives
\[
       \sum_{j<n_0}\operatorname{codim}W_{ij}
          \ge (sw^2/8-\Delta)\binom{\lfloor w/2\rfloor+p}p .
\]
But \(n_0\le10rw\), so the ratio of the binomial in (4) to this last binomial is at most \((20r)^p\) by multiplying the separate ratios. By (1),
\(sw^2/8-\Delta>(20r)^p\Delta\), including at \(\Delta=0\). This contradicts (4).

Choose one leading section in order of increasing \(i\), independent of the first \(i-1\) over that same function field. This is possible since the span at step \(i\) has dimension at least \(i\), regardless of the choices already made. The sections can be taken in the actual spaces over \(K\), since these spaces span after extension. Lift each to the whole jet in its own twist. In the normal associated graded of the center their determinant has nonzero leading coefficient at order \(\sum j_i\le rw/2<n_0\). Thus it gives the required map. Neither a compatible slope filtration nor the same leading normal order for different columns is required.

[Check 296](receipts/296_ordered_columns.json) verifies the estimates with arbitrary gaps, the independent column choices and the failure of two shortcuts. [The defect criterion](DEFECT_RETURN.md) applies the result to the joined problem.
