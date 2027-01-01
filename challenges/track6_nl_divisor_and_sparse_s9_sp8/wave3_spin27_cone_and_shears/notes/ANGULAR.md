# A sharp bound for the direct pencil with any number of sites

Take the direct pencil of [the eight-axis calculation](TRIALITY.md). The rows \(u_i\) may be arbitrary complex pairs and the number of independent rank-448 sites may be any finite positive integer. At a nonzero shift rotate the two exceptional axes so that \(P\) points along the shift and \(Q\) is perpendicular. At zero shift take any such axes. For rank two the mass and the weight are positive and
\[
              \boxed{\qquad a_{QQ}<\kappa=\frac{2436}{3433}
                         =0.7095834547\ldots .\qquad}              \tag{1}
\]
The constant is the supremum over the whole family. This is a bound on a diagonal entry, hence also on the smaller eigenvalue. The horizontal value would be 3 on **both** axes. Proportional columns at a nonzero shift give zero on both, as in [the steering check](ZEROS.md). At zero shift with proportional columns the mass is zero.

The distinction between this family and [general coupled kernels](SPINOR.md) matters. Here the random matrix is a sum of independent four-coordinate inputs embedded by the two complex coordinates, followed by one shift and one inverse. The broader family allows shifts coupling the inputs before restriction. In particular (1) puts no upper bound on the general missing variance in [the six-site comparison](SIX_SITES.md).

## The scalar test

Use \(F,H,W\) from (2) of [the pencil calculation](TRIALITY.md), and put \(T=F_{qq}\), \(\Delta F=F_{pp}+F_{qq}\). We will prove
\[
 {\cal L}=4\kappa H-12T+(3-\kappa)\Delta F/4>0.                      \tag{2}
\]
Indeed \(10752W=16H-\Delta F\) and
\[
        (16H-\Delta F)(\kappa-a_{QQ})
              =4{\cal L}+42 F_q^2/F .
\]
The proof also checks \(16T\ge\Delta F\). This gives \(W>0\) by (2). Rotation and rescaling let us take \(p=1,q=0\) at a nonzero shift. Equivalently rotate the column phases and divide each column by the square root of the shift length. We explain the zero shift separately below.

## The Gram matrix

In (3) and (4) of the pencil calculation use independent positive variables \(s_i\) with moments
\[
 m_j={\bf E}s_i^j=\frac{1}{14\cdot12\cdots(16-2j)},\qquad 0\le j\le4 .
\]
For instance take \(s_i\) to be the reciprocal of a chi-square variable with 16 degrees of freedom. The density is proportional to \(s^{-9}\exp(-1/(2s))\).

Write \(A_{ij}=[ij]\), \(B_{ij}=u_i\overline u_j^t\) for the two-column bracket and the Hermitian product. In this proof set
\[
 G_{ij}=\tfrac12 |A_{ij}|^2\sqrt{s_i s_j},\quad
 p_i=\tfrac14 |u_i|^4 s_i,\quad p_*=\sum_i p_i,\quad
 U_i=(G^2)_{ii}.
\]
In Lorentz coordinates a column is a future null vector \(y_i=(\sqrt{p_i},v_i)\) with \(|v_i|^2=p_i\), and \(G_{ij}=y_i^t\operatorname{diag}(1,-1,-1,-1)y_j\). These are the coordinates of the rank-one Hermitian matrices \(\sqrt{s_i}u_i^t\overline u_i\), up to the common choice of conjugation.

At rank two the span contains a timelike vector. In a Lorentz frame we can write
\[
 y_i'=(\sqrt{\ell_i},z_i),\qquad
     \sum_i y_i' y_i'{}^t=\operatorname{diag}(a,b,c,d),
                \quad b\ge c\ge d\ge0,\quad a=b+c+d>0.
\]
For example diagonalize the real symmetric Gram \(G\). The linear combinations of the \(y_i\) specified by eigenvectors for the nonzero eigenvalues give orthogonal Lorentz vectors, which can be normalized and extended on the unused negative space. Thus the spectrum of \(G\), padded with zeros if necessary, is \(a,-b,-c,-d\). Put
\[
   q_*=bc+bd+cd,\quad e=bcd,\quad
   A=a^2-q_*,\quad B=a q_*-e,\quad C=a e .
\]
The elementary symmetric functions starting at order one are \(0,-A,B,-C\). In particular \(A=\sum_{i<j}G_{ij}^2\), and \(B\) is twice the sum of the triangular products. Both have nonnegative coefficients in the \(s_i\).

Let the original unit time axis have coordinates \((\sqrt{1+|t|^2},t)\) in this frame. Write \(\tau_j=t_j^2\), indexing the three axes by their entries \(j=b,c,d\). In a term indexed by \(j\) denote the other two entries by \(l,m\). Put \(h=\sum_j(a+j)\tau_j\), so \(p_*=a+h\). The first derivatives of \(-e_2,e_3,-e_4\) in the auxiliary variance \(s_0\) are \(p_*,D,E\) with
\[
 \begin{split}
 D&=q_*+\sum_j (a+j)(l+m)\tau_j
   =\sum_{i<k}G_{ik}(2\sqrt{p_i p_k}-G_{ik}),\\
 E&=e+\sum_j(a+j)lm\tau_j .
 \end{split}                                                        \tag{3}
\]
To obtain them, add the time axis as a rank-one update to the diagonal covariance and take principal minors with the Lorentz signs. The expression for \(D\) in the original frame is the sum of the three by three minors containing the extra column. In particular, with \(m_*=\sum_i\sqrt{p_i}\,v_i\),
\[
 |m_*|^2=p_*^2-A-D=h^2+\sum_j(a+j)^2\tau_j
                     \le h(p_*+b).                                 \tag{4}
\]

Here are three estimates on individual sites. We have
\[
 \ell_i\le \frac{ab}{a+b},\qquad U_i\le ab,\quad U_i\le(a+b)\ell_i,
 \qquad (G^3)_{ii}\le ab(c+d).                                       \tag{5}
\]
Indeed \(\ell_i=\sum_j z_{ij}^2\), and the normalized nonzero columns of the frame are orthonormal. Thus \(\sum_{j>0}(1/a+1/j)z_{ij}^2\le1\). The diagonal entries of \(G^2,G^3\) are \(\sum_j(a+j)z_{ij}^2,\sum_j(a^2-j^2)z_{ij}^2\). Use \(j(a-j)\le b(a-b)\) for the last estimate, which follows from \(a=b+c+d\).

## The phase terms

The nonradial terms require more than an estimate of a determinant at a real shift. Use
\[
 M_{ij}=A_{ij}^2\sqrt{s_i s_j}/2,\qquad
 N_{ij}=B_{ij}^2\sqrt{s_i s_j}/2,\qquad K=M\bar M,\qquad
 R_i=(M\bar M M)_{ii},\quad R=\sum_i|R_i|^2 .
\]
Here \(M\) is symmetric and \(N,K\) are positive semidefinite Hermitian matrices. In particular \(K_{ii}=U_i\), \(N_{ii}=2p_i\), \(|N_{ij}|=2\sqrt{p_i p_j}-G_{ij}\). Define
\[
 \begin{split}
  \sigma&=\sum_i\ell_i^2\le a^2 b/(a+b),\qquad J=(b-d)(a+c),\\
  \mu&=A-2cd,\qquad R_0=\sum_{r=b+c,b+d,c+d} r^2(r^2-\mu)^2 .
 \end{split}
\]
The following two bounds will be used together.
\[
                   R\le R_0,\qquad R\le J^2\sigma .                 \tag{6}
\]

For a proof, perform the Lorentz change to the diagonal frame by a determinant-one complex change of the two column coordinates. This is possible because the action on Hermitian matrices preserves determinant and its differential onto the Lie algebra of the connected Lorentz group is an isomorphism. The diagonalizing frame can be chosen oriented and future pointing. Brackets are unchanged. Write \((u,v)\) for a row in this frame, absorbing \(s_i^{1/4}\), and set
\[
          f_i=\big((u^2-v^2)/2,\ i(u^2+v^2)/2,\ uv\big)^t .
\]
We have \(f_i^t f_i=0\), \(\|f_i\|^2=2\ell_i\), \(f_i^t f_j=-M_{ij}\). Direct expansion gives
\(\sum f_i f_i^\dagger=\operatorname{diag}(a-b,a-c,a-d)\)
in matching spatial axes, up to signs and permutation. In detail the real part of each outer product is \(\ell_i I-z_i z_i^t\) in the axes of this formula and its imaginary part is skew and linear in \(\sqrt{\ell_i}z_i\). The latter terms sum to zero. Thus the singular values of \(M\) are \(b+c,b+d,c+d\), with zeros appended. Subtract \(\mu M\) from \(M\bar M M\). Its diagonal is unchanged and its squared Hilbert-Schmidt norm is \(R_0\). Also \(R_i\) is, up to sign, the value on \(f_i\) of the diagonal quadratic form with entries \((a-j)^2\). Subtract the midpoint of its extreme entries times the identity. The new operator norm is \(J/2\) and \(f_i^t f_i=0\). This proves (6).

To keep the coefficients reproducible put
\[
 r_* = 11520\cdot16/m_2,\qquad s_* =16/(49m_2^2),\qquad
 \nu=4\kappa\cdot\frac{2\cdot13440}{49}\frac{128}{m_2^2},\qquad
 \alpha=\frac{12\cdot24 r_*}{\nu}.
\]
In (4) of the pencil calculation write the nonconstant shift harmonics as \(2\operatorname{Re}(r\bar z^4+s\bar z^8)\), \(z=p+iq\). Let \(H_r\) be the part of \(H\) from the fourth harmonic, and \(H_o\) the part from opposite volumes. We use
\[
 \begin{split}
 |r|&\le r_*{\bf E}R,\qquad
 |s|\le s_*{\bf E}\sum_{i<j}G_{ij}^4\le s_*{\bf E}(ab A),\\
 |H_r|&\le 2r_*{\bf E}[ab(c+d)D],\\
 4\kappa H_o&\ge-\nu{\bf E}\sum_i p_i U_i^3 .                       \tag{7}
 \end{split}
\]
Here are details of the moment factors.

* The area in the single-volume term for site \(i\) at \(s_0=0\) is \(4R_i/s_i\). Its coefficient of \(s_0\) is \(4T_i/s_i\), \(T_i=\sum_j M_{ij}N_{ij}\). Neither quotient depends on \(s_i\). The numerical factor of the area square is \(-11520\). This gives \(r=-r_*{\bf E}\sum_i R_i^2\). The factor \(1/4\) in the auxiliary derivative cancels the two from differentiating a square and the two from conjugate volumes. Use \(|R_i|\le (G^3)_{ii}\) and \(\sum_i |T_i|\le 2D\).
* The eighth harmonic has \(s=s_*{\bf E}\sum_{i<j} M_{ij}^4\). The sum of \(G_{ij}^4\) over unordered pairs is at most \(ab A\) by (5).
* In the opposite-volume term, the coefficient of \(s_0\) after dividing by four uses \(B_{ij}^2\) times the cube of \(\sum_k (A_{ik}\overline{A_{jk}})^2s_k\). Multiplying this by \(s_i^2s_j^2/128\) gives \(N_{ij} K_{ij}^3\). The original cube involves neither \(s_i\) nor \(s_j\). Thus \(4\kappa H_o=\nu{\bf E}\sum_{i<j}\operatorname{Re}(N_{ij} K_{ij}^3)\). The matrix of these products is a Gram matrix, by tensoring the four vectors in each row. The sum of all its entries is nonnegative. Its diagonal is \(2p_i U_i^3\), giving the bound.

[Verifier 54](verify_54_moments.py) evaluates these moment replacements in a different way. Signed five-point quadrature integrates the polynomial identities only. It is never used for a positivity argument. It checks the three traces of \(K\) separately and recovers the mass and common second derivative of the [110,592-corner test](receipts/48_pencil.json) and the four-column test. The [values](receipts/54_moments.json) include the separate terms \(-126464/49\) and \(-480000/49\) in the three-column derivative.

Both harmonics have zero Laplacian. Their second derivatives along \(Q\) at the unit shift are \(-24\operatorname{Re}r,-112\operatorname{Re}s\), respectively.

## A variance estimate

The weight used here is
\[
               \Omega=7A^3+35B^2+\tfrac92 AB .
\]
Define \(\Omega=0\) on the zero matrix. The useful inequality is
\[
 {\bf E}\frac{\Omega}{p_*}|m_*|^2
            >\frac19 {\bf E}\frac{\Omega}{p_*}\sum_i p_i^2 .          \tag{8}
\]
To prove it, expand \(\Omega\) into monomials in the variances \(s_i\) with nonnegative coefficients. All exponents \(j_i\) are at most three. For each monomial insert \(1/p_*=\int_0^\infty e^{-t p_*}\,dt\). Write \(p_i=\beta_i s_i\). For fixed \(t\) the tilted variables are independent. The original-frame vector \(m_*\) is a sum of fixed unit vectors times \(p_i\), so its mean squared length dominates the sum of the individual variances.

For one variable \(s=s_i\) of tilted density \(f(s)\) proportional to \(s^{j_i-9}e^{-1/(2s)-t\beta_i s}\), set
\[
       B_f=-(s^2 f)'/f=(7-j_i)s+t\beta_i s^2-1/2.
\]
Integration by parts gives mean zero, \({\bf E}_f s B_f={\bf E}_f s^2\), and \({\bf E}_f B_f^2=(7-j_i){\bf E}_f s^2+2t\beta_i{\bf E}_f s^3\). Cauchy-Schwarz bounds the variance of \(s\) below by the square of the middle expression divided by the last. It is strict for \(t\beta_i>0\). Integrate this inequality over \(t\) with the product of the tilt normalizers, and use Cauchy-Schwarz once more. The integrated denominator is at most nine times the integrated second moment. Indeed the ratio from integrating the term \(t\beta_i s^3\) instead of \(s^2\) is pointwise \(\beta_i s/p_*\le1\) before the remaining integrations. All integrals exist by the density and the indicated powers. Multiply by \(\beta_i^2\), sum over \(i\) and over the monomials. This gives (8).

Two more estimates transfer (8) to the diagonal frame. They retain the dependence on \(h\) even when the original columns are very uneven.
\[
 \begin{split}
   \frac{\sum_i p_i^2}{p_*}
       &\ge \frac{4\sigma}{5a}-\frac{4b}{a}h ,\\
   \sum_i p_i U_i^3
       &\le \tfrac54 (a+b)(ab)^2\sigma
                 +(ab)^3\sum_j(\tfrac54 a+5j)\tau_j .                \tag{9}
 \end{split}
\]
For the first inequality compare the two unit vectors with entries \(\sqrt{p_i/p_*}\) and \(\sqrt{\ell_i/a}\). Their inner product is \(\sqrt{a(1+|t|^2)/p_*}\) by the orthogonality of the frame. Their squared distance is at most \(\sum j\tau_j/a\), by \(2(1-1/\sqrt{1+x})\le x\). When squaring their coordinates, the decrease of each coordinate is bounded by \(2\sqrt{b/(a+b)}\) times its absolute change, by (5). Hence
\[
 \sqrt{\sigma/a}\le \sqrt{\sum p_i^2/p_*}
             + \frac{2b}{a+b}\sqrt h .
\]
Here \(\sum j\tau_j\le b h/(a+b)\). Square with the weighted Cauchy inequality and use \(4b^2/(a+b)^2\le b/a\). For the second inequality, bound
\(p_i=(\sqrt{1+|t|^2}\sqrt{\ell_i}-t\cdot z_i)^2\)
by \(5(1+|t|^2)\ell_i/4+5(t\cdot z_i)^2\). Use (5) and \(\sum_i(t\cdot z_i)^2=\sum j\tau_j\).

## Six polynomial checks

Write the radial polynomial of [verifier 48](verify_48_pencil.py) at \((e_1,e_2,e_3,e_4)=(0,-A,B,-C)\) as
\(\sum P_j |z|^{2j}\). Write \(P\) for the sum of its coefficients and \(P_1'\) for the derivative in \(e_1\) at the unit shift, with all other elementary functions fixed. Use \(P_A,P_B,P_C\) for derivatives of \(P\). The following formulas specify the whole certificate.
\[
 \begin{split}
  r_A&=\kappa P_A/\nu,\qquad
  r_B=(\kappa P_B-8\kappa r_*ab(c+d))/\nu,\qquad r_C=\kappa P_C/\nu,\\
  X&=\frac{\kappa P_1'+\sum_j((3-\kappa)j^2-24j)P_j
                    -12\cdot112s_*ab A}{\nu}
                 +a r_A+q_*r_B+e r_C,\\
  Y_j&=r_A+(l+m)r_B+lm r_C,\qquad Z_0=X-\alpha R_0,\\
  L&=\frac4{45}\Omega-\frac54 a(a+b)(ab)^2 .
 \end{split}                                                       \tag{10}
\]
In fact (3) and (7) give
\[
 \frac{\mathcal L}{\nu}\ge
     {\bf E}\left[X-\alpha R-\sum p_i U_i^3+
                      \sum_j(a+j)Y_j\tau_j\right].
\]
To make a strict lower bound, subtract the positive difference in (8) from the expectation in this display. Now (4) gives \(|m_*|^2/p_*\le (a+b)h/a\). By (9) it suffices to prove
\[
     X-\alpha R+L\sigma/a\ge0
\]
and nonnegativity of the three excess polynomials below.

The checks are the following six polynomials, with one in the last line for each of \(j=b,c,d\).
\[
 \begin{split}
        X&\ge0,\\
        a J^2 Z_0+L R_0&\ge0,\\
        (a+b) Z_0+L a b&\ge0,\\
        (a+j)\big(aY_j-\Omega(a+b+4b/9)\big)
                       -a(ab)^3(5a/4+5j)&\ge0 .                      \tag{11}
 \end{split}
\]
When \(L\ge0\), use \(R\le\min(R_0,J^2\sigma)\). The two linear pieces as functions of \(\sigma\) have their minimum at zero or at the intersection. These are the first two checks. If \(J=0\) then \(R=0\) and the first suffices. When \(L<0\), use \(R\le R_0\) and \(\sigma\le a^2 b/(a+b)\), giving the third. This proves (2).

[Verifier 53](verify_53_angular.py) generates the radial table and the six polynomials using fractions. Substitute \(b=x+y+z,c=y+z,d=z\), with nonnegative \(x,y,z\). Then \(a=x+2y+3z\). Write \(x=aX_1,y=aX_2,z=aX_3\) with \(X_1+2X_2+3X_3=1\). Retain each power of \(a\), raising the degree in \(X_i\) to a common height by multiplying by powers of that last linear form. The heights in order are \(7,57,53,11,11,11\). It suffices for each coefficient in the \(X_i\) to be a nonnegative polynomial on the positive half-line in \(a\). The reader splits that half-line by \(a=1+t\) and \(a=1/(1+t)\), clearing a positive denominator in the second case. After at most eight such splits all coefficients are nonnegative. [The receipt](receipts/53_angular.json) gives the exact counts.

For positivity of the mass, the shift-independent part is already a nonnegative direct determinant average. For the remaining terms the same verifier checks \(P_2\ge 6r_* B^2\), \(P_4\ge 2s_* A^2\) and nonnegative coefficients of the other \(P_j\) in \(x,y,z\). Use (7) with \(R\le\sum_i (G^3)_{ii}^2\le3B^2\). Indeed each diagonal is a subsum of \(B\) and their sum is \(3B\). Also \(P_8=1\). For \(16T-\Delta F\) use \(4j(8-j)P_j\), subtracting \(16\cdot24\cdot 3r_* B^2\) at \(j=2\) and \(16\cdot112 s_* A^2\) at \(j=4\). The same coefficient tests pass.

At zero shift retain just the highest homogeneous terms in the eigenvalues. This follows either by scaling the variances or by homogeneity of the degree-16 determinant. The six checks still hold by taking leading homogeneous parts. The weight in (8) becomes \(7A^3+35B^2\), still strictly positive. The mass is positive because the all-identity corner is positive definite at rank two.

## Attaining the supremum in the limit

Use \(n=6m\) sites, equally repeating the unit complex pairs
\[
 (1,0),\ (0,1),\ (1,\pm1)/\sqrt2,\ (1,\pm i)/\sqrt2.
\]
Scale each pair so its squared norm is \(2\sqrt{14/n}\). Use zero shift. Thus \(p_i=14s_i/n\) and the unit spatial directions run through the six signed coordinate axes. The covariance converges in the required polynomial averages to the diagonal \(1,1/3,1/3,1/3\). Indeed expanding each product, terms with a repeated site index are \(O(1/n)\), since the required per-site moments go only through order four. Each pure volume uses at least two units of site variance degree on one site. Equivalently each such occupied site uses eight powers of its column scale, giving \(O(n^{-2})\) before summing that index. Their total contribution tends to zero.

The limiting values \(A=2/3,B=8/27,C=1/27,D=1/3,E=1/27\) give
\[
 F=\frac{1007933194240}{81},\quad H=\frac{173665157120}{9},
 \quad T=\frac{136230993920}{27},\quad W/F=1/448 .
\]
The mean vanishes at zero shift. Substitution gives \(a_{QQ}=2436/3433\), as claimed. All columns may be approximated by Gaussian rationals since the inequalities are strict at each finite input. This sharpness statement concerns determinant pencils. It does not assert that each such input realizes an irreducible quiver.
