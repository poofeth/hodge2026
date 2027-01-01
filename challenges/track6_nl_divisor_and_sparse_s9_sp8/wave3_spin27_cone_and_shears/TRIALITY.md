# A two-variable determinant for any number of sites

The entire normalized character of one rank-448 site has a short formula involving eight ordinary variables and two volume forms. This gives a way to vary the coupling through complex coefficients while keeping both missing directions visible. The [four-site example](receipts/48_pencil.json) does not improve the critical pair.

## One site

Use the chart of [the return](RETURN.md) in four spatial coordinates. Write the exterior generators in order \(p,q\), with each eight-vector ordered by the two spin entries followed by the four spatial entries. A spatial slope \(S\) gives the two-form with upper right block \(-i X\otimes S\). This section uses normalized character, dividing by rank. Take these eight alternating matrices \(\Omega_j\), specifying the upper right block of the first six, then giving the last two in full.
\[
 I_8,\quad JII,\quad -iZII,\quad iXXI,\quad iXZI,\quad iXJJ,
 \qquad iIJII,\quad ZJII .
\]
Here \(Z\) in a word denotes the diagonal Pauli matrix. Split into the two eigenspaces of the last \(J\) using the columns \(e_\pm=(1,\pm i)^t/\sqrt2\) in each pair. Write \(v_\pm\) for the dual coordinate volumes on these two eight-spaces.

Let \(x\) be conditionally Gaussian with eight independent components of variance \(s\). Use the linear functional
\[
       {\bf E}s^k=1/(14\cdot12\cdots(16-2k)),\qquad 0\le k\le4
\]
with the empty product one. Expectations here just contract polynomials of bounded degree. The answer is
\[
 \boxed{\quad \Phi={\bf E}\exp(\Omega(x))-\tfrac17(v_++v_-),
          \qquad\Omega(x)=\sum_j x_j\Omega_j .\quad}               \tag{1}
\]
Indeed the coefficient of \((\sum \Omega_j^2)^k\) from the Gaussian is
\(1/(4^k k!(7)_{\rm falling,k})\). [Verifier 47](verify_47_triality.py) forms the scaled minors of each of the 48 spatial matrices in the original basis and compares all exterior coefficients with (1). The terms on both sides in exterior degrees \(0,4,8,12,16\) have respectively \(1,68,208,68,1\) nonzero entries. In the original basis the sum of the volumes has 128 nonzero entries. Each takes one index in every consecutive pair and has coefficient \((-1)^{j/2}/8\) if the number \(j\) of second indices is even.

In the eigenbasis \(\Omega(x)\) is mixed between the two eight-spaces. Its upper right block \(A(x)\) satisfies
\[
       A(x)^t M A(x)=(x^tx)M,\qquad M=JXJ=M^{-1}=M^t .
\]
The same verifier checks all polarizations, as well as the signs of the next two directions.

## The coupling

Use two output sites. Each input column \(u_i\in\mathbb C^2\) gives a real \(8\) by \(4\) matrix \(U_i\) by replacing each entry \(a+ib\) by \(aI_4+b\,IJ\). Let \(S_i\) be the independent site reflections. In this ordering take \(P=JJX,\ Q=JJZ,\ C_1=IXI\). Define
\[
 \mathcal F(p,q,r)={\bf E}\det\left(\sum U_iS_iU_i^t+pP+qQ+rC_1\right)^2,
 \qquad F=\mathcal F(p,q,0),\quad H=\partial_r^2\mathcal F(p,q,0).
\]
There is no invertibility condition for this calculation. As in [the coupled case](COUPLED.md), terms of corank one can matter to \(H\).

The next formulas concern the centered inverse without the extra factor of two in [the rotation](ROTATION.md). They give the coefficient \(w\) of \(Z\), mean slope coordinates \(\mu\) before centering, and the matrix \(a\) in the two unused directions. A scalar variance \(3\) on one of these directions means that its defect vanishes. Use ordinary derivatives in \((p,q)\).
\[
 \begin{split}
 W&=(16H-\Delta F)/10752,\quad w=W/F,\quad \mu=\nabla F/(16F),\\
 a&=3I_2+\frac1W\left(\frac{\operatorname{Hess} F-H I_2}{224}
                 -\frac{\nabla F(\nabla F)^t}{256F}\right).
 \end{split}                                                       \tag{2}
\]
These entries read the component \(wZ+(w/2)\sum_{ij}(a-3I)_{ij}h_i h_j\) after centering. To check this, pair with the squares of the ten axes in [the metric calculation](verify_44_metric.py). The eight retained directions have equal second derivative \(H\) by the common Clifford action. In the eigenbasis used here they rotate the \(x\) in (1) and preserve both volumes. Inversion conjugates this rotation action into itself, with the same two exceptions. The ten squared axes have Gram diagonal 480 and off-diagonal 32. Thus before centering their derivative sum is \(8H+\Delta F\). Subtracting the average in the eight retained directions removes the common trace contribution. The coefficient of the exceptional square divided by two is the corresponding derivative difference divided by 224. Subtract the mean square to obtain (2). The same identity for a rotated exceptional axis determines the cross entry. This argument only needs the orthogonal projection onto these quadratic forms.

## Radial contribution

Write \(z=p+iq\). The upper and lower diagonal blocks on the two eigenspaces have matrices \(\bar z J\otimes M,-zJ\otimes M\). The mixed block is a sum of \(\bar u_i u_i^t\otimes A(x_i)\). Add the identity two by two matrix for a test variable of variance \(s_0\) on the same eight axes. Extract \(\tfrac14\partial_{s_0}|_0\) to obtain \(H\). The factor is \(2/8\) by Gaussian differentiation and invariance. Equation (1) also gives pure volumes which are included separately below.

Identify Hermitian two by two matrices with Lorentz four-space by determinant. Write \(g_i\) for the matrix \(\bar u_i u_i^t\) in Pauli coordinates and \(g_0=I_2\). The bilinear Gram has entries
\[
   G_{00}=1,\qquad G_{0i}=|u_i|^2/2,\qquad
   G_{ij}=|[ij]|^2/2,\qquad [ij]=\det(u_i,u_j).
\]
Set \(Y=\sum x_i g_i^t\), \(\eta=\operatorname{diag}(1,-1,-1,-1)\). The Pfaffian for the radial part equals
\[
 \prod_{\epsilon\in\{1,-1\}^4}
     \left(i|z|+\sum_{j=1}^4\epsilon_j\sqrt{\lambda_j}\right),
 \qquad \lambda_j=\operatorname{eig}_j(Y^tY\eta).                    \tag{3}
\]
Here the sign is fixed by the leading coefficient one. To see this, reduce \(M\) to the identity by congruence and one unit \(A\) to the identity. The other seven blocks are skew Clifford matrices. Rotations on the eight variables act by determinant-one changes on the two spin spaces, obtained by exponentiating products of pairs of the Clifford generators. Determinant-one changes of basis of the two site coordinates give Lorentz rotations. Indeed the infinitesimal action \(B\mapsto LB+BL^\dagger\) of traceless complex two by two matrices on Hermitian matrices is injective with six real dimensions and preserves determinant. For full column rank, simultaneous reduction of the positive form \(Y^tY\) and \(\eta\) gives one time and three spatial axes. Choose signs to preserve the two orientations. Rotate the four mutually perpendicular columns in the eight-space. The mixed block then has form
\[
      T=l_0 I+\sum_{j=1}^3 l_j\sigma_j\otimes\gamma_j ,
\]
where \(\sigma_j\) are the three Hermitian Pauli matrices and the \(\gamma_j\) anticommute and square to minus one. The three tensor products commute. All joint eigenvalues \((\pm i,\pm i,\pm i)\) have multiplicity two, since every nonempty product has zero trace by Clifford anticommutation. Conjugation by \(J\) in the site factor takes \(T^t\) to \(T\). Block elimination now gives the squared Pfaffian as \(\det(|z|^2 I+T^2)\), which gives (3) with eigenvalues \(l_0^2,-l_1^2,-l_2^2,-l_3^2\). Polynomial continuation handles singular columns.

For completeness [verifier 48](verify_48_pencil.py) computes the radial polynomial without drawing Gaussian samples. Its variables are \(e_j=\sum_{|I|=j}\det(G_{II})\prod_{i\in I}s_i\) and \(|z|^2\). Only terms of degree at most one in \(e_1=s_0\) are needed. The routine first expands (3) by the logarithmic derivative of the product. At total power \(k\) in the \(\lambda\)'s, the recurrence for a fixed exponent vector \(a\) strips every \(0<b\le a\) with multiplier \(-8(2|b|)!/\prod_j(2b_j)!\), divides by \(k\), then accounts for \((i|z|)^{-2k}\). Inclusion and exclusion of coinciding indices converts the result to products of power sums.

For an eight by eight symmetric test matrix \(T\) the moment generating function of \(Y\eta Y^t\) is
\[
       \exp\left(\sum_{j\ge1}\frac{2^{j-1}}j
                     \operatorname{tr}(T^j)\,p_j\right),
\]
where \(p_j\) are the power sums from \(e_1,\ldots,e_4\). This follows by diagonalizing the covariance in the Gaussian integral or expanding its determinant at zero. To contract with a power sum of order \(m\), take \(\operatorname{tr}(D^m)\) with \(D_{ij}T_{kl}=(\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk})/2\). The code iterates \(2D\) instead. On \(fT^k\) it contributes \(2\sum_j j f_{p_j(T)}T^{j+k-1}\) and
\[
     f\left(kT^{k-1}+\sum_{b=0}^{k-1}\operatorname{tr}(T^b)T^{k-1-b}\right).
\]
The 26 nonzero coefficients are in [receipt 48](receipts/48_pencil.json) in the order of the four elementary powers, the power of \(|z|^2\), and the integer coefficient.

## The volume terms

Write \(B_{ij}=u_i^t\bar u_j\) and \(d=-1/7\). The following terms are added before taking the scale moments or extracting the test derivative. In the first two lines add their conjugates as well.
\[
\begin{split}
 &16\cdot8\cdot10\cdot7\cdot9\,d\bar z^4
   \sum_i\left(\sum_{j<k}s_js_k([ij][ik]\overline{[jk]})^2
                 +s_0\sum_j s_j([ij]B_{ij})^2\right)^2,\\
 &d^2\bar z^8\sum_{i<j}[ij]^8,\\
 &8\cdot10\cdot12\cdot14\,d^2
      \sum_{i\ne j}\left(\sum_k s_k([ik]\overline{[jk]})^2+s_0 B_{ij}^2\right)^4,\\
 &d^4\sum_{\substack{i<j,\ k<l\\|\{i,j,k,l\}|=4}}
                       [ij]^8\overline{[kl]}^8.
\end{split}                                                        \tag{4}
\]
For one volume, take the remaining site coordinate by wedging with the occupied column. This gives the brackets in (4). Eliminating the opposite two sites leaves the skew part \(A(a)A(b)^t-A(b)A(a)^t\) in orthonormal spin coordinates. Its Pfaffian is \(16((a^ta)(b^tb)-(a^tb)^2)^2\) with the displayed volume orientation. This follows by rotating \(a,b\) to the first two coordinates, where the skew part is twice a unit Clifford matrix times their area. The sign can also be fixed by the nonreal three-column comparison below. The expected squared Gram determinant of two eight-dimensional Gaussian columns is \(8\cdot10\cdot7\cdot9\) times the squared covariance determinant, by orthogonal projection of the second column. The covariance determinant gives the first parenthesis. For opposite volumes there is just one remaining mixed matrix, whose determinant is the fourth power of the squared length. The corresponding moment is \(8\cdot10\cdot12\cdot14\). Two volumes of a common sign fill that eigenspace, leaving either a full opposite pair of sites or two more volumes. A single opposite volume would leave a one-dimensional restriction of \(J\), which is zero.

## Comparisons

The two coordinate columns at \(p=1,q=0\) give \(w=11/464\), \(a=\operatorname{diag}(3,5/11)\) as expected. For the three columns \((1,1),(0,1),(1+2i,1)\), with \(p=1,q=2\), direct summation over all 110,592 corners gives
\[
       \mathcal F=\frac{653178733+2994958556\,r^2}{49}+O(r^3).
\]
The verifier obtains both coefficients again from (3) and (4). Conjugating the volume phases or dropping the first line of (4) breaks both checks. The columns \((1,0),(0,1),(1,1),(1,i)\) give diagonal variances about \(0.709,0.406\) at \((1,0)\). These are determinant comparisons. They do not certify new irreducible arrows beyond the systems separately constructed in this directory.
