# A positive fourth-character degree from one quaternionic plane

Write \(\theta\) for the principal polarization on the Gaussian sixteenfold. A hyperholomorphic bundle with its unitary connection is polystable of slope zero for this polarization. For such a bundle \(G\) of rank \(r\) we have the implication
\[
        \operatorname{ch}_2(G)=bZ,\ b>0
        \quad\Longrightarrow\quad
 \boxed{\quad
 \frac{\int \operatorname{ch}_4(G)\,\theta^{12}/12!}
      {\int \theta^{16}/16!}\ \ge\ \frac9{455}\frac{b^2}{r} .\quad}      \tag{1}
\]
This also holds for the character of a finite irreducible hyperholomorphic arrow system with \(b_{\rm arrow}^2=0\). There is no assumption on separate summands or on the direction of the fourth character. The constant is a lower bound. When the stronger hypotheses of [the fourth-character ratio](FOURTH.md) apply, use that sharper result.

The proof permits rational transport of the Gaussian quaternionic structure, and singular reflexive factors as in [the six-direction application](SIXTH_DEGREE.md). In that application the fourth character is known only **after integration** on the cut fourfold. One cannot use its coefficient on a particular plane as if it were known to vanish.

## A matrix inequality in complex dimension four

On a flat quaternionic two-plane \(W\) of complex dimension four in the tangent space use a unitary paired frame as in [the trace proof](TRACE_BOUND.md). Denote by \(S_W\) the transpose of the negative coefficient matrix of the restricted second character in \(pp\bar p\bar p\) order. It is Hermitian, and transposing does not change its eigenvalues. Let \(c_W\) be the coefficient of the restricted fourth character relative to \(\theta_W^4/4!\). These restrictions refer to the constant representatives.

For a smooth stable hyperholomorphic bundle of rank \(r\) on a quaternionic four-torus first take \(W\) to be the whole tangent space. Put
\[
             f=e_0e_1+e_2e_3,\qquad J_2=ff^\dagger-I_6,\qquad S=S_W.
\]
Juxtaposition of translation indices denotes wedge. The form \(J_2\) has signature \((1,5)\), positive on \(f\). We have
\[
                       S J_2 S-r c_W J_2\succeq0,\qquad
                  \operatorname{tr}S=f^\dagger S f\ge0.               \tag{2}
\]
To see the first inequality let \(x=z_u\) be the product of the two Chern-normalized Atiyah evaluations, extended linearly to a translation bivector \(u\). In the harmonic algebra subtract \(\operatorname{tr}(x)/r\) times the identity. This class is primitive since contraction lands in the trace-free degree-zero endomorphisms, zero by stability. Thus the negative top trace pairing with its quaternionic adjoint is nonnegative. Before scalar subtraction the pairing is \(-c_W u^\dagger J_2 u\). Indeed the four translation indices give the coefficient of the fourth character by the trace formula, and \(u\wedge u^\natural\) has coefficient \(u^\dagger J_2u\). Each of the two curvature signs occurs twice, once for each translation. The scalar correction adds \(u^\dagger S J_2 S u/r\). In \(\bar p\) coordinates the trace map is exactly the transpose in the definition of \(S\), with the negative sign from the second character. Changing to \(q\) coordinates preserves \(J_2\) since the paired change is unitary and fixes \(f\).

For the trace identity expand the normalized curvature pointwise in a real orthonormal basis of Hermitian coefficient matrices. Each contribution is that of a quaternionic line slope \(M\), hence the transpose of \(-\Lambda^2 M\). In paired eigenvectors \(M\) has entries \(x,-x,y,-y\), giving \(x^2+y^2\) for both sides. Integrate and use the constant representative. This reasoning includes bundles of nonzero first character with hyperholomorphic connection.

Two consequences of (2) will be useful.

* We have \(c_W\ge0\). Take a nonzero \(u\) perpendicular to both \(f\) and \(Sf\). The resulting inequality is \(r c_W\|u\|^2\ge\|Su\|^2\). If \(c_W=0\), the image of \(S\) has nonnegative \(J_2\) form. It has dimension at most one. By the trace condition \(S\) is positive semidefinite in this case.
* For \(c_W>0\), every negative eigenvalue \(\lambda\) of \(S\) satisfies \(\lambda^2\le r c_W\). Use \(f/\sqrt2\) as first basis vector and write the first column as \((s,z)\). Then \(s\ge0\), \(s^2-\|z\|^2\ge r c_W>0\). An eigenvector \((v,w)\) for \(\lambda<0\) satisfies \((s-\lambda)v=-z^\dagger w\), so \(|v|<\|w\|\). Apply (2) to it, with negative \(J_2\) norm.

For a polystable bundle add the stable estimates and apply Cauchy-Schwarz to \(\sum_i\sqrt{r_i c_i}\). The result on the four-torus is
\[
                 c_W\ge0,\qquad S_W\succeq-\sqrt{r c_W}\,I_6 .         \tag{3}
\]
We do not assume the separate trace maps proportional to the total one.

On a Gaussian torus, a quaternionic plane rational for the lattice gives an actual subtorus. Restrict a hyperholomorphic connection to it. It remains unitary and hyperholomorphic and hence polystable, so (3) holds. Such planes are dense by perturbing the two quaternionic generators to rational vectors. Thus (3) holds for every plane. It also follows for irreducible square-zero systems directly. Apply equation (5) of [the trace proof](TRACE_BOUND.md) to the trace-free translation class, then let the metric contraction concentrate on \(W\) as in [the two-plane argument](TRIANGLE.md). The trace-free correction uses a closed scalar class. The four translation indices and the scalar trace have exactly the same top pairings as above for \(u\) supported on \(W\). The trace identity is again the pointwise calculation on the restricted curvature. This latter proof does not require irreducibility after restriction.

## An exact negative eigenvalue

Take the quaternionic plane with paired orthonormal basis \(x,jx,y,jy\) where
\[
 x=(e_0+i e_2+e_5+i e_7)/2,\qquad
 y=(e_8+i e_{10}+e_{13}+i e_{15})/2 ,
\]
and \(j\) is antilinear, sending each even vector to the next odd one and each odd one to minus the previous one. Pull the formula for \(Z\) back to this plane. In lexicographic order of pairs the matrix is
\[
        S_W(Z)=
     \begin{pmatrix}
       12&0&0&0&0&6\\
       0&6&0&0&0&0\\
       0&0&0&6&0&0\\
       0&0&6&0&0&0\\
       0&0&0&0&6&0\\
       6&0&0&0&0&12
     \end{pmatrix}.
\]
The antisymmetric combination of the middle two coordinates has eigenvalue \(-6\). In particular \(c_W\ge36 b^2/r\) by (3). The vector uses a sum of bivectors. Replacing it by the test of a single decomposable bivector need not detect this sign.

## From a plane to the integral

Let \(\alpha\) be the real fourth character, invariant under the unit quaternions. Write \(F(W)\) for its coefficient on quaternionic two-planes as above. Use invariant probability measure on the Grassmannian under \(\operatorname{Sp}(8)\). Then
\[
       \frac{\int \alpha\,\theta^{12}/12!}{\int\theta^{16}/16!}
                         =476\int F(W)\,dW .                          \tag{4}
\]
Here is an elementary way to see that the two functionals are proportional. Average the form under \(\operatorname{Sp}(8)\). Both functionals are unchanged. In degree eight the invariants of this group together with the right unit quaternions form one line. To check this, decompose into eight quaternionic lines. Sign changes force every occupied line to occur two or four times. On a line the left unit quaternions fix just the three right Kahler forms in exterior degree two, by their commuting skew operators. The terms with four different lines thus give a symmetric four-linear tensor on \(\mathbb R^3\), by permutations of lines. It is rotation invariant under the right action, so is fixed up to scale by polarizing the squared Euclidean norm squared. Every term with a line occupied four times is determined by terms with fewer such lines. Rotate that line into an unused one. The terms using only one of the two lines contribute \(\cos^4 t+\sin^4 t\) times the original coefficient, strictly less than one as a multiplier at a genuine mixing angle. The remaining nonzero terms use two entries on each of the two lines. This proves the dimension bound by induction.

For the normalization average \(\theta_J^4/4!\) over the sphere of induced complex structures \(J\). On every quaternionic two-plane this has coefficient one. If \(u\) is the scalar product with the given complex structure, the top exterior coefficient of \(\exp(\theta+t\theta_J)\), relative to the unit volume, is \((1+2ut+t^2)^8\), by the quaternionic relations. The average of its fourth coefficient is
\[
      [t^4]\,\frac{(1+t)^{18}-(1-t)^{18}}{36t}
                          =\binom{18}5/18=476 .
\]
This gives (4).

Finally the functions \(F\) obtained this way lie in an invariant finite-dimensional space of dimension at most
\[
                        N=\binom{16}4^2-\binom{16}3\binom{16}5
                         =866320 .
\]
Indeed these are the multiplicities of weights zero and two in degree eight for the quaternionic circle, subtracted to count the trivial summands of \(\operatorname{SU}(2)\). Each nontrivial even highest weight contributes once to each weight and odd ones to neither. For an orthonormal basis of the function space the sum of its squared absolute values at a plane is constant by transitivity, hence equal to the dimension by integration. Therefore
\[
          \|F\|_\infty^2\le N\int |F|^2
                          \le N\|F\|_\infty\int F ,
\]
using (3). Insert the explicit value bound at the displayed plane into (4) to obtain (1).

[Check 168](receipts/168_plane_energy.json) uses the exterior formula before taking the restriction, checks all six eigenvectors, the rank-one case, all 55 polarizations of the line trace identity and the averaging arithmetic. Reversing the time orientation would invalidate the spectral conclusion. The singular line example detects it.
