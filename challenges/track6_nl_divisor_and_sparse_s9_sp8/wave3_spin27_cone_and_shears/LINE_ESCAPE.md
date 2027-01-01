# The line quotient cannot grow in a transverse direction

This is the numerical part of [the arbitrary line result](ANY_LINE.md). The fourfold \(X\) is cut out of the marked product by twelve equal polar cuts. Write \(H\) for the class of a very ample positive multiple of the product polarization. Use \(\langle\alpha\rangle=\int_X\alpha/H^4\) on classes of top degree. Every real divisor class is the restriction of a Hermitian matrix by weak Lefschetz. We normalize so \(H\) is the identity.

For a class \(W\) write \(x_i\), \(1\le i\le16\), for its eigenvalues. Put
\[
                w=\langle H^3 W\rangle,\quad
                v=\langle H^2 W^2\rangle,\quad z=\langle H W^3\rangle .
\]
They are the elementary symmetric functions of degrees one, two, three divided by \(16,120,560\), respectively. Indeed the normalized integral of \((H+aW)^{16}\) on the product is the determinant of \(1+aW\). Restriction to \(X\) supplies exactly the twelve missing polar factors. Inserting the rank-one class of a unit eigenvector gives \(1/16\) times the corresponding averages on the other fifteen eigenvalues. We use all real directions as cohomology tests, without requiring the matrices of the individual projectors to be integral.

## The Chern data

Take positive integers \(u,q\), \(r=u-q\), and a fixed positive \(k\). Put \(R=r-k,\ U=u-k,\ m=r+4k=R+5k\). Let \(W\) range over integral divisor classes. The hypotheses are \(m\ge0\) and the following Chern formulas, with \(C_j\) fixed, \(C_1=5kH\).
\[
 \begin{split}
 c_1&=mH,\\
 c_2&= C_2+5kR H^2-qHW,\\
 c_3&= C_3+R H C_2+qHW((U-5k)H-W),\\
 c_4&= C_4+R H C_3
      -qHW\big((UH-W)^2-5kH(UH-W)+C_2\big).
 \end{split}                                                         \tag{1}
\]
Assume \(c_2,c_3,c_4\) are effective or zero and
\[
                           \langle c_2^2\rangle\ge\langle c_1c_3\rangle .
                                                                         \tag{2}
\]
We claim that, as \(u\) tends to infinity,
\[
                                q\|W\|=O(1+m) .                         \tag{3}
\]
All norms on the fixed finite-dimensional spaces are equivalent. An effective class has norm at most a constant times its degree, by integration of fixed test forms against its positive cycle. The constants below are independent of the eigenbasis.

## The very negative case

Write \(s=1+m\). Since \(c_2\) is effective, \(qw\) is bounded above by \(O(s)\). Also \(\|qHW\|=O(s+|qw|)\) from (1). Cup product by \(H\) on divisor classes is injective by hard Lefschetz. Failure of (3) therefore gives a subsequence with
\[
                  w<0,\qquad q|w|/s\to\infty,\qquad
                           \|W\|=O(|w|).
\]
The degree of \(c_3\) and the square of \(c_2\) give
\[
      v\le (U-5k)w+O(s/q),\qquad
                 0\le\langle c_2^2\rangle=q^2v+O(sq|w|+s^2).
\]
Together they imply \(U-5k\le O(s/(q|w|))+O(s/q)\), using \(s/(q|w|)\to0\). Since \(s\le u+4k+1\), this forces \(q\) bounded. Pass to a constant \(q\). Then \(s/U\to1,\ |w|/U\to\infty\) and \(\langle c_2^2\rangle=O(U|w|)\). By (2) the degree of \(c_3\) is \(O(|w|)\), hence the **whole** class has the same norm bound. In particular
\[
                            HW(UH-W)=O(|w|)
\]
in degree six.

Set \(S=\sum x_i=16w,\ E_2=\sum_{i<j}x_i x_j\). Test first against \(H\), then against each rank-one projector. We get
\[
   E_2=\tfrac{15}{2}US+O(|w|),\qquad
     E_2-x_i(S-x_i)=7U(S-x_i)+O(|w|).
\]
Consequently each \(x_i\) satisfies
\[
                    x_i^2+(7U-S)x_i+US/2=O(|w|).                     \tag{4}
\]
The two roots of the polynomial on the left have distance asymptotic to \(|S|\). Its negative root divided by \(S\) tends to one, and its positive root divided by \(U\) tends to \(1/2\), by their sum and product. Equation (4) puts each eigenvalue within \(O(1)\) of one of the roots. The sum forces exactly one eigenvalue near the negative root.

For the elementary symmetric averages this means
\[
                   v/(Uw)\to1,\qquad z/(U^2w)\to3/4 .
\]
The second limit counts 105 triples using the exceptional eigenvalue, with the two remaining factors each asymptotic to \(U/2\). Now divide the last equation of (1) by \(q U^2|w|\). The term using the square gives
\[
           \frac{\langle c_4\rangle}{q U^2|w|}
                           \ \longrightarrow\ 1-2+3/4=-1/4 .
\]
All terms of smaller order vanish by the bounds above, including the one with \(C_2\). This contradicts effectivity. It proves (3). Dropping the fourth character would lose this last exclusion.

## A finite limiting identity

We also need the following exact implication for an arbitrary real divisor class \(M\):
\[
                  HM(H-M)=0\text{ in }H^6(X,\mathbb R)
                  \quad\Longrightarrow\quad M=0\ \text{or}\ H .       \tag{5}
\]
Here is a short proof. Use the same averages for \(M\). We have \(w=v\le w^2\), with equality in the inequality only if all eigenvalues agree, by Hodge index. If \(w<0\), (4) with \(U=1\) holds with zero error. Its roots \(\rho_-,\rho_+\) satisfy \(\rho_-<0<\rho_+<1/2\), by the values at zero and \(1/2\). If the negative root occurs \(j\ge1\) times then
\[
                       (j-1)\rho_-+(15-j)\rho_+=7
\]
by subtracting the sum of the roots from \(S\). The left side is strictly smaller than seven, including when \(j=16\). Thus \(w<0\) is impossible. Replacing \(M\) by \(H-M\) excludes \(w>1\). Only \(w=0,1\) remain and equality in Hodge index proves (5).

[Check 151](receipts/151_escape.json) derives the Chern polynomials by Newton identities and compares 1,260 omitted-direction formulas. The test with one eigenvalue \(-U^4\) and the other fifteen equal to \(U/2\) exhibits the sign of the fourth coefficient. It includes the multiplicity test of (5) and an example with a vanishing scalar test and nonzero directional errors.
