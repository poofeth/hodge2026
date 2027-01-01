# A fixed rank and Hilbert polynomial at the common jet

We can choose the data in [the gluing proof](DESCENT.md) and [the determinant argument](JETS.md) so that the following hold on one fixed family of fourfolds.

* Before the final polar twist and four-column reduction, the bundle on the glued base has **rank eight** and trivial determinant. Its central character is \(8+bZ|_X\) with one positive integer \(b\).
* On the full seven-dimensional disk, its class at the common six-jet has a compatible system of **integral algebraic \(K_0\) extensions** to all higher infinitesimal orders.
* At each order separately the class has an actual rank-eight representative of trivial determinant on the fourfold. Their Hilbert polynomial is one and the same. This also fixes the virtual class of the rank-four quotient after the final twist.

For context, [Bloch, Esnault and Kerz, Question 1.5 and Appendix B](https://arxiv.org/pdf/1310.1773#page=3) discuss the gap between lifting classes and algebraizing them. A related [fixed-presentation-rank construction for K3 correspondences](https://rstation.ai/problems/hodge_conjecture/papers/159) also separates the rank from the degree of the presentation.

The representatives in the third statement are not shown to restrict to each other, or even to the chosen central bundle. In fact the construction can produce unbounded bundles even for the trivial class. We give the precise boundedness issue below.

## Matching the actual class of the jet

Write \(A_n=A/\mathfrak m^n\) and \(Y_n=\mathcal B_{A_n}\), with \(A\) as in the gluing proof. In this note \(A_n\) denotes a full thickening, distinguished from a branch ring by the context. Use the classes \(z_n\) lifting the distinguished central class \(c\). The expression
\[
                  z_n^*=\left.P(T)z_m\right|_{Y_n}
                             \quad(m\text{ sufficiently large})
\]
is well defined. Indeed for each target \(n\), (2) and (3) of the gluing proof annihilate the relative weight-two group after restriction from a sufficiently high stage on the full disk. Differences of two candidate lifts come from this group upon comparing at the smaller of their two stages. The same argument gives compatibility for all \(n\). This makes a rational pro-class before any choice of a bundle.

Strengthen the last step of that proof by testing pro-exactness at stage **seven** instead of one. In (5) there, choose \(n\) with zero transition of the error group to stage seven. For \(w_n\) take the pullback of \(z_n^*\) under \(A_n\to R/\mathfrak n^n\). Its branch restrictions agree with the fixed normalization tuple by the same annihilation on the branches. The class \(\gamma\) obtained by exactness now agrees with this pair at stage seven. In particular its image under \(R\to A_7\) is \(z_7^*\). Indeed that map sends \(\mathfrak n\) into \(\mathfrak m/\mathfrak m^7\), and the composite from \(A_7\) is the identity. We may retain just Adams weight two in \(\gamma\) by the finite Grassmannian argument. This keeps the agreements since all the prescribed images have weight two.

Choose a positive integer \(b\) and an integral class \(y_R\) representing \(b\gamma\). After taking a further fixed multiple we can assume its determinant trivial. In fact the determinant of the integral class is torsion, since \(\det\psi^2\) on \(K_0\) gives twice the determinant in additive Picard notation, and \(b\gamma\) has eigenvalue four. No further multiple will be needed as the order increases.

Here is the reason we can continue integrally. For a nilpotent closed immersion between these schemes the relative \(K\)-groups are uniquely divisible. On affine opens apply [Gabber rigidity, as stated in Clausen, Mathew and Morrow, Theorem 1.4](https://arxiv.org/pdf/1803.10897#page=3) for every integer \(q>0\). The ideal is nilpotent and \(q\) is a unit. The finite-coefficient relative spectrum vanishes. For the nonconnective version on affine rings the negative groups are already nil-invariant, by the Bass description from ordinary \(K_0\) on polynomial and Laurent polynomial extensions. Finite affine descent gives the assertion on the schemes, also in degree minus one. Thus multiplication by \(q\) is invertible on each relative group.

Start with the integral restriction \(y_7\) of \(y_R\). If \(y_n\) has rational image \(b z_n^*\), its boundary in \(K_{-1}(Y_{n+1},Y_n)\) is zero rationally, so zero integrally. Choose an integral lift. The rational difference from \(b z_{n+1}^*\) comes from relative \(K_0\), hence can be corrected integrally by divisibility. This gives \(y_{n+1}\) restricting to the actual \(y_n\). Restrict to the fourfolds and add the class of eight trivial lines. The determinant remains trivial. Its rational class is zero in the Picard group and the kernel of restriction to the reduced fiber has no torsion. For example the nilpotent unit sheaf identifies with the additive ideal by the finite logarithm and the constant units of the central fiber lift. This works for all the indicated Artin bases. On the glued base we already arranged the determinant.

## Representing the classes with eight rows

Let \(\mathcal X\) stand for one of the fourfold families over \(\operatorname{Spec}R\) or over a full Artin base. Fix the relative ample line \(H\) of [the jet construction](JETS.md). For a rank-zero integral class \(x\) on \(\mathcal X\), write \(x=[E]-[F]\) with both bundles globally generated. Here are details ensuring this is possible even over the singular base.

Start with vector bundle representatives, using the ample line over an affine base. For large \(a\) five sections of \(H^a\) have empty common zero locus on the central fourfold by generation and the dimension count. They can be chosen among global sections over the base. By properness the same holds everywhere. The exact Koszul complex gives \((1-[H^a])^5=0\), hence
\[
       [G]=5[G(a)]-10[G(2a)]+10[G(3a)]-5[G(4a)]+[G(5a)],
       \qquad G(i)=G\otimes H^i .
\]
Apply this to both original representatives, with \(a\) large enough for every positive twist in use to be generated. Collect the two signs. The ranks agree, say \(r\), and we may add trivial summands to have \(r\ge4\).

Choose general maps
\[
           \mathcal O^{r-4}\hookrightarrow E,\qquad
           \mathcal O^{r+4}\twoheadrightarrow F .
\]
They have the indicated ranks everywhere, since failure on the central fiber has expected codimension five, and again by properness. The maps are locally split also over nonreduced bases by their unit minors. Let \(E'\) be the first cokernel and \(K\) the second kernel. Then
\[
       V=E'\oplus K,\qquad
       \operatorname{rank}E'=\operatorname{rank}K=4,\qquad
                      [V]=8[\mathcal O]+x .                          \tag{1}
\]
This single formula applies first to \(y_R|_{\mathcal X_R}\) and then to each \(y_n|_{\mathcal X_{A_n}}\). It is the actual \(K_0\) class that agrees on restriction. We have not used a surjectivity assertion for a space of bundles.

On \(\mathcal X_R\) use this \(V\) directly in the determinant construction. Fix one sufficiently large \(l\) and use \(G=V\otimes H^l\), now of rank eight. Four everywhere independent initial columns reduce the determinant to a four by four matrix. In the notation \(c_1(H)=e\theta\) the line of the determinant is \(H^{8l}\), and the primitive pushforward calculation becomes
\[
               p_*\eta=28(le)^2\theta^2-bZ|_X.
\]
The central determinant, cuts, sections, and \(l\) are fixed. The argument in [the jet proof](JETS.md) gives all the analytic branches and the matching unramified jets on this choice. Its rank-four target \(W\) has a compatible system of virtual extensions on the full disk, given by \((8+y_n|_{\mathcal X_{A_n}})[H^l]-4\). This follows for the actual jet of \(W\) by the choice at stage seven. Lifting \(W\) itself with its sections would be stronger.

## The polynomial and the boundedness issue

Use the product principal class \(\theta\) to write the Hilbert polynomial at the central fiber. For powers of \(H\) replace \(s\) by \(es\). For \(V\) in (1) the polynomial is
\[
     P_{8,b}(s)=\sum_{j=0}^{12}(-1)^j\binom{12}j
                  \left(8(s-jt)^{16}-384b(s-jt)^{14}\right).         \tag{2}
\]
Indeed the normal bundle of the fourfold has twelve summands of class \(t\theta\), so Riemann-Roch on the ambient abelian variety uses the multiplier \((1-\exp(-t\theta))^{12}\). The coefficient \(384\) is \((8/5)16\cdot15\) from \(\int Z\theta^{14}=-(8/5)16!\). In particular the rank-four virtual polynomial is \(P_{8,b}(s+le)-4P_{1,0}(s)\), with the first index denoting the rank. [Check 109](receipts/109_fixed.json) uses an independent Todd expansion, the fourth finite difference and the changing primitive coefficient.

For this representation method one concrete missing bound is the degree of the generated positive half \(E'\) in (1). Its determinant equals that of \(K^\vee\) when the total determinant is trivial. Both halves \(E'\) and \(K^\vee\) are generated and admit surjections from eight trivial lines by the same dimension count. If their degrees against \(\theta^3\) were bounded for arbitrarily high orders, their classifying maps into the fixed Grassmannian would be bounded. In fact the Plucker line is nef and its fourth and mixed intersections are bounded by repeated log concavity against an ample class, or use the same inequalities after adding the ample class. Thus the graph degrees in a fixed product embedding would be bounded. This would provide finite type parameter spaces. Such a bound is not implied by (2).

To see the difficulty already for \(x=0\), take \(E=F=H^a\oplus\mathcal O^3\). These are generated for large \(a\) and \(r=4\). The first half of (1) contains \(H^a\) and the second compensates it exactly in \(K_0\). The resulting bundles have class \(8[\mathcal O]\) for every \(a\), with unbounded degrees of line subbundles. Any bounded family has a single twist making all duals generated, which precludes this. This example does not rule out a different bounded choice for the primitive class. It explains why the uniform rank and polynomial and the agreement on the jet in \(K_0\) do not yet give a seven-dimensional lift of the determinant.
