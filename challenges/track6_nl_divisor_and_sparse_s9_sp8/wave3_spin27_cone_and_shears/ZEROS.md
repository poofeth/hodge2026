# What the small eigenvalues measure

The small eigenvalues in the three, four and five site searches of the [steering note](STEERING_DIRECTIVE.md) are reproducible. They approach a regular locus with positive weight. The two directions there have the largest defect in this normalization. They do not give propagation.

## Identify the matrix first

Use \(P,Q,F,H,W,w\) from [the two-variable pencil](TRIALITY.md). At \(p=1,q=0\), write \(T=\operatorname{Hess}F\) and \(g=\nabla F\). The last subtraction in the exploratory reader was
\[
       a=3I-d/W,\qquad d=(HI-T)/224+gg^t/(256F).
\]
Here \(W=Fw\), so dividing \(d\) and \(W\) by the mass gives the same ratio. The centered second character in the tested coordinates is
\[
           w Z-\frac{1}{2F}\sum_{i,j=1}^2 d_{ij} h_i h_j .
\]
Thus equality requires **\(d=0\)**, or \(a=3I\). In particular, a zero eigenvalue in the returned matrix means that the corresponding correction has coefficient \(-3w/2\). A separate sign check comes from the [critical pair](SIX.md), already known to preserve one of these directions. The pair gives \(a=\operatorname{diag}(3,5/11)\), with the preserved direction first.

## An exact family with both eigenvalues zero

For any \(n\ge 1\) take all site rows equal to \((1,0)\). Set \(R=\sum_i S_i\) and \(B=JX\). At the evaluation point each matrix and its inverse have forms
\[
         \begin{pmatrix}R&B\\ B^t&0\end{pmatrix},
   \qquad
         \begin{pmatrix}0&B\\ B^t&-B^tRB\end{pmatrix}.
\]
Thus **every** corner is invertible. The original mean of \(S_i\) is zero. Centering removes the fixed off-diagonal blocks, leaving only the last four-coordinate block. In fact \(F=(p^2+q^2)^8\). At the evaluation point \(g=(16,0)\), \(T=\operatorname{diag}(240,16)\) and \(H=16+8n\). For the last formula, in the Lorentz Gram expansion only the diagonal test and the pairs formed by the test with one site survive to first order in the test variance. The formula for \(n=3\) is also checked by the sum of all 110,592 individual determinant squares through the quadratic coefficient. It follows that
\[
                 F=1,\qquad w=n/84,\qquad d=3WI,\qquad a=0.
\]
No assertion about realizing a quiver is needed to reject these inputs. Their second characters already fail the necessary test.

At any proportional input where \(W>0\), this zero is degenerate. Write \(A_{ij}=[ij]\) for a column minor. Every entry of \(F-(p^2+q^2)^8\), as a polynomial in \(p,q\), vanishes to at least fourth order in the minors. The radial part starts with two factors of \(|A_{ij}|^2\) because its site Gram has zero diagonal. Each pure volume term contains at least four minor factors. At the evaluation point, the \(H\) term cancels identically in
\[
              W a=(T-I\Delta F/16)/224-gg^t/(256 F).
\]
The right side vanishes on the leading polynomial. Therefore \(a\) is of fourth or higher order in perturbations off the proportional locus. Its differential there is zero.

## Saved numerical cases

[Verifier 52](verify_52_zeros.py) uses the printed rows to four decimal places as exact rationals. It checks the following bounds by signs of rational principal minors. The displayed numbers in [the receipt](receipts/52_zeros.json) are rounded after the checks.

| Sites | Mass | Weight | Larger diagonal of \(a\) |
| --- | ---: | ---: | ---: |
| 3 | 1.000000000211 | 0.04594030 | \(2.257\,10^{-10}\) |
| 4 | 1.000000000127 | 0.13278680 | \(4.682\,10^{-11}\) |
| 5 | 1.000000000297 | 0.15089714 | \(9.676\,10^{-11}\) |

Both eigenvalues at each recorded input are strictly between zero and \(10^{-9}\). The normalized defect \(d/W\) has both eigenvalues above \(3-10^{-9}\). A perturbation near these points therefore cannot turn the observed small numbers into a zero defect.
