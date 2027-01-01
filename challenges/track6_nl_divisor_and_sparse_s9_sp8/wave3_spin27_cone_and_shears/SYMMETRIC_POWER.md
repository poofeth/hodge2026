# Symmetric powers improve the best independent Gaussian shift

There are finite irreducible systems whose averaged squared projection onto \(Z\) satisfies
\[
                         \boxed{\quad \cos^2_Z>0.99897970951 .\quad}     \tag{1}
\]
Before averaging one can take a stable hyperholomorphic bundle with exactly six simultaneous horizontal directions. In fact the sixth variance parameter in the notation of [the return](RETURN.md) satisfies
\[
                         1.79846618<a<1.79849 .
\]
The target is \(a=3\). The improvement over the earlier projection is small. Its significance is that it exceeds the **maximum over all axial shifts** in the independent Gaussian calculation from the same critical input. [Verifier 43](verify_43_optimum.py) gives that maximum as less than \(0.998979707613\).

## The limit law

Use the small [one-kernel realization](KERNEL.md) and its split line system, of total rank \(r\) in (1) of that proof. List its slopes with repetitions \(S_1,\ldots,S_r\). Write \(h=h_Q\), \(w=11/116\), and
\[
     \chi=\frac1r\sum_i e^{h_{S_i}}, \qquad
     C=\chi_2=wZ-\frac{14}{116}h^2 .
\]
All formulas use the common rational unit of slope. Take the symmetric power of order \(n\) with the induced curved arrows. By [the coefficient Lie argument](LIE.md) it is irreducible. A uniform monomial in the \(r\) labeled basis vectors gives counts \(n_i\ge0\) with sum \(n\), each weak composition equally likely. Its slope is \(\sum_i n_i S_i\). The character is still horizontal in the six chosen directions and for \(N_I\). Indeed the symmetric-power formula uses only products of \(\chi\) with its homogeneous components rescaled. The mean stays zero.

Divide the sums by \(n\) and multiply by \(\sqrt{r+1}\) in the numerical calculation. As \(n\) tends to infinity the weights \(n_i/n\) tend to uniform measure on the simplex by Riemann sums. Its monomial of exponents \(a_i\) has mean \(\prod a_i!/(r)_{\sum a_i}\), where \((r)_k=r(r+1)\cdots(r+k-1)\). This follows by successive integrations. In particular the scaling restores the original covariance. The limiting character \(Y\) is even by [the parity argument](PROFILES.md) and has
\[
 Y_{2j}=\frac{(r+1)^j}{(r)_{2j}}
         \left[\exp\left(r\sum_{b=1}^8(2b-1)!\chi_{2b}\right)\right]_{2j}.
                                                                         \tag{2}
\]
To derive this, expand \(\prod_i(1-z h_{S_i})^{-1}\) and take its logarithm. The simplex moment divides each homogeneous component of this product by the rising factorial. This computation uses the actual rank \(r\), including all multiplicities.

The inverse at the end uses the same shift as in [17](receipts/17_return.json), which here is \(th\) with \(t=\sqrt w\,(3538487/500000)\). In particular \(t^2\) is rational. For a character \(X\) invariant in the six directions and for \(N_I\), put
\[
      F(t)= [Xe^{th}]_{\rm top},\quad
      W(t)= [\eta X e^{th}]_{\rm top},\qquad
      \eta=(5Z-8h^2)/32256 .
\]
The bracket is in units of \(h^{16}/16!\). Inversion interchanges complementary orders by the exterior Fourier operator. For symmetric slopes this is the ordinary Hodge star on the exponential, up to simultaneous sign on the slopes. In fact in a real orthonormal diagonalization the coefficients are complementary minors of the two opposite diagonal blocks, and \(\det(H\otimes S)=\det(S)^2\). The degree-two sign is positive. The Gram matrix on \(Z,h^2\) is \(\left(\begin{smallmatrix}7680&768\\768&480\end{smallmatrix}\right)\), hence \(\eta\) extracts the coefficient of \(Z\). The [invariant count](BALANCE.md) shows that these two axes suffice. Thus the two polynomials agree with [the determinant convention](PROFILES.md). Applying (1) there gives
\[
             a(X)=-\frac15+
           \frac{F''/240-(tF')^2/(256t^2 F)}{W}.                       \tag{3}
\]

## Why the sign changes

The independent Gaussian corresponds to \(e^C\). To first order in \(1/r\) the symmetric limit (2) equals
\[
                e^C\left(1+\frac{6\chi_4-2C^2}{r}\right)+O(r^{-2}).
\]
Indeed the coefficient change on \(C^j/j!\) is \(-2j(j-1)/r\) to first order. Compare the first correction \((\chi_4-C^2/2)/n\) from independent sums of \(n\) copies.

In this linear term we can replace \(\chi_4\) by its color average
\[
                    B=(5Z^2-14Zh^2+10h^4)/1392 .
\]
There are three independent coefficients by [the color count](receipts/27_singlets.json). The coefficient of \(Z^2\) is \(145w^2/363\) from [the restriction test](BALANCE.md). The other two follow by the entries \(1036/29,\ 33/58\) on the single-copy boundary of [the two profile tables](receipts/37_profiles.json). These are independent linear conditions since pairing the pure \(h^4\) term with \(\eta h^{10}\) gives zero and pairing the \(Zh^2\) term does not. It follows that
\[
             (6B-2C^2)/w^2=(48Z^2-196Zh^2+188h^4)/121 .
\]
Differentiating (3) at \(e^C\) in the direction \(e^C(6B-2C^2)\) gives a value between **4.9275 and 4.9276**. In the independent-sum direction it is negative. The sign gives a reason to try symmetric powers. A separate finite-rank bound is needed.

## Controlling every remaining term

The following estimates use the Hermitian norm of forms in orthonormal coordinates. First,
\[
  841\|\chi_{2j}\|^2=
  (841,49176,1013180,9270184,34449014,9270184,1013180,49176,841)_j .
\]
Indeed \(*\chi=\chi\). In the original pair input the two four-space blocks are even as checked in [37](verify_37_profiles.py), so one may simultaneously negate both reflections at the level of characters. For a pair matrix \(S^2=I\), this changes \(R=P-2(S+P)^{-1}\) into \(-R^{-1}\) and multiplies the mass by \(\det(R)^2\) on the regular locus. On stacks it interchanges the two rows of blocks up to a sign and fixed \(P\) actions, so the identity extends to the singular terms. More explicitly \(X(-S)=-P Y(S),\ Y(-S)=-P X(S)\). Thus the new slope is \(P R^{-1}P=-R^{-1}\) on regular inputs. The \(P\) conjugation fixes \(\chi\), and the complementary-minor identity proves the assertion everywhere. [The direct graph check](receipts/44_metric.json) tests these identities at every corner. Equivalently, the star on mixed real symmetric characters acts on stacks by swapping the two rows of blocks. For an invertible graph projection this follows by real orthogonal diagonalization, and the exchange acts by complementary minors even at singular projections, by continuity. The norm list now follows from the anti-diagonal of the mass table in [37](receipts/37_profiles.json).

For completeness the Gram computation on polynomials in \(Z,h\) is given here. In [the Clifford expression](BALANCE.md) write \(Z=\sum_{i=0}^9 h_i^2\), \(h_0=h\) up to sign. The ten skew matrices are unitary, and their ratios to the first are anticommuting skew-Hermitian units. This also follows directly using \(i(E+F),E-F\) on the two pure blocks and the eight mixed forms. For real coefficient vectors \(x,y\),
\[
    \left\langle e^{\sum x_i h_i},e^{\sum y_i h_i}\right\rangle
                   =(1+2x\cdot y+|x|^2|y|^2)^8 .
\]
In fact the product of the adjoint matrix at \(x\) with the one at \(y\) is a scalar \(x\cdot y\) plus a skew-Hermitian part with squared magnitude \(|x|^2|y|^2-(x\cdot y)^2\). The two eigenvalues have equal multiplicities by the trace. The inner product of the two exponentials is the square root of the determinant of one plus this product, with constant term one. This last identity follows by expanding the Pfaffian of the block skew matrix with the two forms on the diagonal and identity pairing off the diagonal, or by the exterior Gaussian expansion.

Average the last nine coordinates independently over spheres of squared radii \(u,v\). The resulting polynomial is the average of
\[
      ((1+xy)^2+uv+uy^2+vx^2+2c\sqrt{uv})^8
\]
where \(x,y\) now denote the axial coordinates and
\(E c^{2j}=(2j-1)!!/(9\cdot11\cdots(7+2j))\) with zero odd moments. Extract \(u^i v^j x^{k-2i} y^{k-2j}\) and undo the factorials and radial Laplacian factors \(2^i i!\,9\cdot11\cdots(7+2i)\) and the analogous factor at \(j\). This computes the Gram matrix in \((Z-h^2)^i h^{k-2i}\). Binomial expansion gives the required Gram on \(Z^i h^{k-2i}\). The [reader](verify_42_symmetric.py) checks the degree-two Gram and the top row against the independent integration formula of [the earlier calculation](BALANCE.md).

For each partition \(\lambda\) of \(j\le8\) let \(m_i\) count its parts \(i\). Its scalar in (2) is
\[
  c_\lambda=\frac{(r+1)^j r^{\sum m_i}}{(r)_{2j}}
                         \prod_i\frac{((2i-1)!)^{m_i}}{m_i!}.
\]
For the 16 partitions using just ones and at most one two, evaluate the term exactly using \(C,B\). On every other partition put \(p=m_1,\ D=\prod_{i\ge2}\chi_{2i}^{m_i}\), and \(k=16-2\sum_{i\ge2}i m_i,\ q=16-2j\). We use
\[
      \|D\|\le \frac{(16-k)!}{\prod_{i\ge2}((2i)!)^{m_i}}
                       \prod_{i\ge2}\|\chi_{2i}\|^{m_i}.
\]
This is the wedge norm inequality on bidegrees \((d,d)\), by Cauchy-Schwarz over the two sets of partitions of the holomorphic and antiholomorphic indices.

Write \(a_0=a(e^C)\) and \(m=t F'_0/(16F_0)\) for its scaled mean. Keep the linear expression
\[
          H=F''/240+(m^2 F-m\,t F'/8)/t^2-(a_0+1/5)W .
\]
Then
\[
      a(Y)-a_0=\frac{H-(tF'-16m F)^2/(256 t^2 F)}{W} .                \tag{4}
\]
For the partition above the absolute error from omitting its term in \(H\) is bounded by \(c_\lambda t^q\|D\|/q!\) times the norm of the following **one** class:
\[
 C^p\left[
   \frac{m^2-qm/8+q(q-1)/240}{t^2}h^q
    - (a_0+1/5)\frac{q(q-1)}{t^2}\eta h^{q-2}\right].
\]
Omit the second term for \(q=0\). The class is complementary to \(D\), so this is the usual top-pairing estimate. Bound the errors for \(F,tF',W\) the same way, with the bracket replaced respectively by \(h^q,qh^q,q(q-1)\eta h^{q-2}/t^2\). Use the rational Gram evaluation above and round each square root upwards. Substitute the resulting intervals in (4), with a lower bound for each positive denominator.

[Receipt 42](receipts/42_symmetric.json) gives the five enclosures and the exact first derivatives. The weakest lower bound for \(a(Y)\) is greater than 1.79846618871. [The independent Gaussian optimizer](verify_43_optimum.py) writes \(a(e^C)\) as a quotient of polynomials in the squared shift after normalizing \(w\) to one. Its derivative numerator has one sign change, and goes from positive to negative between 50 and 51. Bisection in fractions and positive coefficients of the original quotient give [the exact bracket](receipts/43_optimum.json). This is a maximum for the one-parameter comparison, with no claim of a global maximum.

## Finite systems

The squared projection for \(a\) is \(4(a+17)^2/[5((a+6)^2+14(a+6)+113)]\), increasing up to three on this range. Here is a finite specification for (1), using [verifier 45](verify_45_finite.py). Put \(n=32r\) and \(v=(r+1)/(n(r+n))\). The actual slopes in common units are the sums \(\sum n_i S_i\). Multiply them by \(\sqrt v\) only for computing the bound, so the second character is \(C\). The relevant identity for the whole symmetric power is
\[
 \prod_{i=1}^r(1-u e^{h_{S_i}})^{-1}
     =(1-u)^{-r}\exp\left(r\sum_{b=1}^8
                 \chi_{2b}\sum_{l\ge1}l^{2b-1}u^l\right).
\]
Indeed the logarithm follows from the geometric series and parity. Extract \(u^n\), divide by the rank \(\binom{r+n-1}n\), then multiply degree \(2j\) by \(v^j\).

Write \(\sum l^k u^l=A_k(u)/(1-u)^{k+1}\), starting with \(A_0=u\) and applying \(u\,d/du\). If \(\prod_{i\in\lambda} A_{2i-1}(u)=\sum d_l u^l\), the exact replacement for the simplex coefficient is
\[
   \frac{v^j r^{\sum m_i}}{(r)_{2j}\prod m_i!}
       \sum_{l=0}^{2j} d_l\, n(n-1)\cdots(n-l+1)(r+n)_{2j-l}.
\]
This follows by the binomial theorem. The reader checks every partition against direct series extraction at four small input pairs, including power one. It uses the same bound (4) with these coefficients. The baseline constants \(m,a_0\) in (4) may be fixed independently of the new shift, since the identity is completion of a square.

In unnormalized units add \(bQ/1009\), using the numerator in [receipt 45](receipts/45_finite.json) for rank \(r\). These numerators are prime to 1009. The 2,304 rational slopes (2) of [the kernel](KERNEL.md) are all integral at this prime. In fact, after clearing the two row blocks as in that calculation, the 36 distinct absolute determinants are all units there. This proves invertibility for **every** monomial at once. Multiply the shifted sum by 1009 and reduce to \(bQ\). The rational squared shift to use in (4) is now \(v b^2/1009^2\). The enclosures put the finite output strictly between 1.7984661884 and 1.7984844467. The projection is strictly above (1).

The common denominators can be cleared by isogenies as in [the earlier shift](RETURN.md). If different product lines of the same slope have distinct flat parts, the transformed simple types remain distinct under the equivalence. On a splitting cover the deck argument preserves the proportions grouped by slope, including any merged line types. Irreducibility of the initial power uses [the Lie test](LIE.md).

The six directions persist before averaging by the character and transform argument of [the regular rotation](ROTATION.md). The [graph and isogeny argument](RETURN.md) gives a stable hyperholomorphic bundle on the marked fiber. One may realize the averaged ray by the translated tensor there, or include a pair of nonzero arrows and use a sufficiently large relative pullback on the stable factor. The strict inequalities persist. None of these steps attains \(a=3\).
