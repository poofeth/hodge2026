# Four interacting sites before projection

Four rank-448 sites admit a determinant calculation with just 835 starting patterns. In the symmetric example below the two exceptional variances after centering are
\[
                         3,\qquad 104491/89606.
\]
The second is about \(1.1661161\). The example helps compare interactions with the two-site value \(5/11\), but the [symmetric power](INTEGRAL.md) still gives the larger final value. The calculations here concern characters. We separate the real parameter used to find the fraction from finite rational data.

## Matrix and signs

Use the eigenspaces and spin matrices of [the one-site calculation](TRIALITY.md). A complex skew matrix \(K\) on the sites specifies a real symmetric shift \(\widehat K\) with off-diagonal blocks
\[
       \widehat K_{ij}=\operatorname{Re}(K_{ij})JX-
                                 \operatorname{Im}(K_{ij})JZ .
\]
For independent reflections use
\[
      F(K)={\bf E}\det\left(\operatorname{diag}(S_i)+\widehat K\right)^2 .
\]
The Gaussian spinor form of this expectation has diagonal eigenspace blocks \(K\otimes M,-\bar K\otimes M\). Make the same basis change at each site to give metric \(I_8\) in each eigenspace and to make the mixed \(A(x)\) the octonion multiplication table in [verifier 49](verify_49_spinor.py).

Here is a sign check for this change. For the first two mixed directions \(A_0=JII,\ A_1=XJI\). Write the change as \(U,V\), with \(U^t M U=I\) and \(V=A_0^{-1}U^{-t}\). Then \(V^t M V=I\) and \(U^t A_0 V=I\). The seven skew Clifford matrices are unique up to orthogonal conjugation and a sign on the last generator. Indeed the words in the first six give 64 independent matrices by trace orthogonality. Every nonidentity word has vanishing trace by anticommuting with one of the six. Thus the map matching them to the six displayed multiplication matrices is an isomorphism of matrix algebras, implemented by a change of basis using the images of matrix units. Its transpose times itself commutes with all six, so it can be made orthogonal. The seventh is a signed product of the first six. Its choice of sign has no effect on Gaussian moments. Now
\[
       \operatorname{pf}(A_1 A_0^{-1}M)=1,\qquad
       \operatorname{pf}(\Gamma_1)=-1
\]
for the octonion generator \(\Gamma_1\). Hence \(\det U=\det V=-1\). Both volume coefficients in (1) of the one-site calculation change from \(-1/7\) to \(+1/7\).

For subsets \(I,J\) of the eight coordinates, define \(T_{I,J}\) as the moment of the minor \(A(x)_{I,J}\) of equal size. Also set \(T_{\varnothing,[8]}=T_{[8],\varnothing}=1/7\). All other unequal sizes give zero. The integer matrix \(14T\) has just 704 nonzero entries. Compute the two- and four-minors directly by pairing the Gaussian letters, with fourth moment three for four equal letters. For complementary six-minors use \(A(x)^t A(x)=|x|^2 I\) and determinant \(|x|^8\). This gives the signed complementary two-minor times \(|x|^4\), whose Gaussian contraction multiplies the two-letter moment by \(10\cdot12\) at unit variance. The ratio of the scale moments cancels that factor. The top minor has moment one.

## Grouping the Pfaffian terms

Fix any number \(m\) of sites. In each plus coordinate \(a\) the intersite shift contributes one Pfaffian \(K_{R_a,R_a}\) on an even subset of the sites. Use the convention that an empty Pfaffian is one. At site \(j\) the remaining plus coordinates form \(I_j=\{a:j\notin R_a\}\). Do the same on the minus side, with subsets \(S_a\) and \(J_j\). Let \(\sigma(R)\) be the sign for sorting from order by coordinate into order by site. The answer is
\[
  F(K)=
  \sum_{R,S}\sigma(R)\sigma(S)
  \left(\prod_j T_{I_j,J_j}\right)
  \left(\prod_a\operatorname{pf}K_{R_a,R_a}\,
                       \overline{\operatorname{pf}K_{S_a,S_a}}\right).       \tag{1}
\]
To see the signs, a mixed \(2h\)-minor has exterior sign \((-1)^h\). These signs cancel the signs of the minus shift, since a volume changes the relevant count by eight. The signs from inserting the residual coordinates into their sites multiply to one. In a fixed eigenspace every coordinate occurs in an even number of shift factors counted by incidence. The two total counts of residual pairs have the same parity. This leaves precisely the two sorting signs.

For fixed \(R\), first sum over the other side. This sum, with \(\sigma(R)\) included, is invariant under permuting the eight entries of \(R\). In detail, lift a permutation to a signed permutation of determinant one by a single sign if needed. The sign change contributes one by the evenness of the incident subsets. Every special orthogonal change on the plus side extends to a change on the minus and vector sides preserving the trilinear form \(p^t A(x)q\). This follows by exponentiating the products of pairs of the eight Clifford matrices. On the plus side their 28 skew generators span the skew matrices by trace orthogonality. The minus shift, Gaussian and volumes stay fixed. In the resulting site coordinates the sorting sign accounts for reordering the plus exterior factors. This proves the grouping rule. It applies **after summing on the minus side**, with actual Pfaffians. Treating all sub-Pfaffians as independent variables in this symmetry argument would be incorrect.

Keep one sorted \(R\) and multiply by its multinomial orbit size. On the minus side list the nonzero columns at each site, leaving the longest list for last. Its mask is forced by evenness of each \(S_a\). The exclusive or of all the \(J_j\) must be zero for even \(m\) and the full mask for odd \(m\). On four sites 835 patterns remain. The integer formula has 2,259 terms, or 23,487 after expanding the four by four Pfaffian and collecting. The expanded coefficient matrix is symmetric under interchange of the two monomials. The [receipt](receipts/49_spinor.json) also checks the product of two separate pairs and a three-site case against [48](receipts/48_pencil.json).

## The four-site example

Order the six upper entries as \(12,13,14,23,24,34\). Put \(\zeta=\exp(i\pi/16)\) and set
\[
 \begin{split}
 K&=(0,\zeta^{-1},\zeta,\zeta,-\zeta^3,0)/\sqrt2,\\
 L_{ij}&=K_{ij}c_{ij},\quad
 c=(0,1-i,1+i,1+i,1-i,0)/2.
 \end{split}
\]
The matrix \(K\) is skew unitary. The matrix \(L\) has rank two, its two nonzero singular values are one, and \(L(K-L)^\dagger=0\). Also \(\operatorname{pf}(K+zL)=\zeta^2(1+z)\). Thus \(K\) consists of two orthogonal pairs with one selected by \(L\).

The example lies at a real critical transform. In the selected pair write \(V\) for the compression of \((\operatorname{diag}(S_i)+\widehat K)^{-1}\), with mass proportional to the squared determinant. Use \(Y=P-2V\) in the selected basis. Polynomial identities are continued through singular corners. Let \(D(z,\bar z)=F(K+zL)\). The top polynomial \(f(p,q)\) for \(Y+pP+qQ\) is
\[
    f(p,q)=\frac{|1+p+iq|^{16}}{D(0,0)}\,
               D\left(\frac{-2}{1+p+iq},\frac{-2}{1+p-iq}\right).        \tag{2}
\]
This is determinant multiplication followed by the rank update in the selected pair. In particular, when recovering the degree-two mixed entries it is essential to include the factor \(-2\). The two signs of \(q\) can be interchanged here since the polynomial is even in \(q\).

The extra retained axis is \(P\). One way to see this directly is to use the graph transfer of [the six directions](SIX.md). The skew unitary \(K\) replaces \(P\) on the larger spatial space. Its real symmetric matrix squares to one, exchanges the two \(IJ\) eigenspaces, and anticommutes with all three repeated \(C\)'s. For this generator the additional terms cancel by the individual reflection squares exactly as for the original pair. The other five period directions and \(N_I\) give the original simultaneous identities. Compression to the selected pair respects these actions, since the pair is invariant under \(K\) composed with conjugation, and the site change of basis commutes with the repeated \(C\)'s. The fourth generator in the spatial list is \(P\) on that pair. Equivalently on exterior tensors the same transfer is an identity for the rotation of the eight common variables and the extra \(P\).

Consequently, for this even polynomial, if \(B=[p^{14}]f(p,0)\) and \(T=[q^{14}]f(0,q)\), then
\[
                 w=(15B-T)/5376,\qquad a=3+(T-B)/(112w).
\]
These are the two diagonal Gram comparisons of [the one-site calculation](TRIALITY.md). For the unshifted inverse use \(B=[p^2]f(p,0),\ T=[q^2]f(0,q)\) since \(f(0,0)=1\). The exact values are
\[
 \begin{array}{c|cc}
      &w&a\\ \hline
   Y &89606/1110905&104491/89606\\
   Y^{-1}&89254/1110905&100619/89254 .
 \end{array}
\]
The phase arithmetic here is rational. The common power of \(\sqrt2\) in any paired term is even, and the net phase exponent is a multiple of eight. This follows from the site degrees, which agree modulo eight between the two signs. The verifier checks these divisibilities, the vanishing of the imaginary coefficients and the full polynomial. These fractions refer to the character calculation at the stated phase. They do not require treating an irrational matrix as an isogeny.

## A derivative for arbitrary shifts

The unitary hypothesis can be dropped when computing both exceptional variances. Let \(u,v\) be the two complex columns used for the output, \(L=u\wedge v\). In real spatial coordinates a column entry \(a+ib\) acts by \(aI_4+b\,IJ\). Use the complex convention for \(u,v\) which gives \(K+zL\) on the plus side. In the real convention for the column maps this is conjugation of the entries if the opposite eigenspace is used. Define
\[
  F=F(K),\quad D=2\partial_z F,\quad C=2\partial_z\partial_{\bar z}F,
                  \qquad E=2\partial_z^2 F
\]
at zero on that line. The ordinary variables are \(z=p-iq\). Thus the two real diagonal Hessian entries are \(C\pm\operatorname{Re} E\) and the off-diagonal entry is \(\operatorname{Im} E\). The gradient is \((\operatorname{Re}D,\operatorname{Im}D)\).

Introduce an auxiliary fifth site with upper border \(b\) and retain exactly the term with six internal indices on each side of that site in (1). This is a polynomial \(A(b,\bar b)\) of bidegree \((2,2)\). Substitute \(b=\lambda u+\rho v\). Define \(G\) as the sum of the coefficients of \(|\lambda|^4,|\rho|^4\) and **half** the coefficient of \(|\lambda\rho|^2\). Then the second derivative in one of the eight common axes is
\[
                          H=\tfrac72G+\tfrac18 C .                    \tag{3}
\]

Here is a derivation. The output in an ordinary common axis gives a mixed insertion with site matrix \(u u^\dagger+v v^\dagger\), up to the simultaneous conjugation convention. Average the square over the eight axes, since these derivatives are equal. The spin factor is
\[
 \tfrac18\sum_j (\Gamma_j)_{ab}(\Gamma_j)_{cd}
        =\tfrac18(\delta_{ac}\delta_{bd}+W_{ac,bd}).
\]
By the Clifford relations the residual tensor \(W\) is alternating in each pair and equals half the unit-variance two-minor moment. For a single column \(u\), collecting ordered pairs of distinct spin indices gives \(4W/8\) with the mixed exterior sign. The complementary six-minor of the auxiliary site gives the same sign and \(W/7\), by the two-minor calculation above. Their ratio is \(7/2\). Symmetry in the two column slots on each side of the alternating spin term gives the stated half coefficient for the cross product. In the Kronecker term the two equal spin indices on each side force the alternating site product \(u\wedge v\). Collecting both orders gives \(2/8\) times \(\partial_z\partial_{\bar z} F\). The mixed exterior sign cancels that of the minus shift. This gives the other term in (3).

In the normalization of the compressed inverse, before doubling as in (2), [the two-axis formula](TRIALITY.md) simplifies to
\[
        \boxed{\quad w=G/(192 F),\qquad
            \operatorname{tr}a=\frac{3}{4G}(2C-|D|^2/F)
                          =\frac{3F}{G}\partial_z\partial_{\bar z}\log F .\quad}    \tag{4}
\]
In particular the centering term is a squared first derivative. Just maximizing \(C\) does not optimize this expression.

[Verifier 50](verify_50_auxiliary.py) uses 7,792 primary patterns and 113,316 terms. In a rational skew unitary example with \(K=(0,1+i,1+i,1+i,-1-i,0)/2\), the two variances are \(3,6405/5588\). The [receipt](receipts/50_auxiliary.json) also has a genuinely mixed example. For the separate direct comparison, take the first three entries on sites \(12,13,23\) to be \(1-2i,1-2i,2i\), with the fourth site isolated. Eliminate the third reflection using \(S^{-1}=S\). Conjugation by \(JX\) preserves (1) of the one-site calculation, as does negation. A determinant-one change of the two output sites by rows \((1,0),(-1,1)\) takes the three columns of the direct example in [48](receipts/48_pencil.json) to \((1,0),(0,1),(1+2i,-2i)\). It takes the test identity to the two-column quadratic form used in 50. Thus both the mass and the derivative have independent direct sums. Dropping either term of (3), or dropping the middle symmetric product in \(G\), would affect the result.
