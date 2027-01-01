# Seven compatible normal sections on one fixed determinant

There is a smooth complete-intersection fourfold \(X\) in the marked Gaussian sixteenfold and a nodal divisor \(D\) on it with the following properties.

1. \(D\) is the determinant of four sections of one rank-four bundle. The kernel incidence gives a small resolution with a divisor class having nonzero primitive pairing.
2. The tangent map from the equisingular deformation space of \(D\), over the prescribed family of fourfolds, onto the seven period coordinates has a linear right inverse. The same seven infinitesimal motions work on **all** the coordinate hyperplanes.
3. There is one equisingular lift over \(\mathbb C[t_0,\ldots,t_6]/(t_0,\ldots,t_6)^7\). There are analytic equisingular families over the seven individual hyperplanes agreeing with its restrictions through degree six. The families use the period coordinates themselves. There is no base change by roots.

This is an existence argument. It fixes the seven coordinate hyperplanes once and uses the ordinary algebraic \(K_0\) class of [the gluing proof](DESCENT.md). It changes the central object from the [split determinant](TANGENT.md), where the tangent map was zero. We do not know whether this new equisingular locus is smooth or whether the seven-parameter lift extends to all orders.

## From a virtual class to one matrix

Use \(A,R,\mathcal B_R\) and \(\gamma\) from that proof. Let \(H\) denote a relative ample line with central class \(e\theta\) on the completed family over \(A\), chosen from the analytic family. One may take the pullback of the normalized Poincare line by the graph of the polarization, with \(e=2\). Clear denominators by a positive integer \(b\). We may write
\[
                         b\gamma=[E]-[F]
\]
for vector bundles on \(\mathcal B_R\). The scheme has an ample line over an affine noetherian base, so perfect complexes admit bounded vector bundle representatives. For \(a\) large take a surjection \(\mathcal O^h\to F^\vee\otimes H^a\). Dualizing and twisting gives a locally split injection \(F\to(H^a)^h\) with vector bundle quotient \(Q\). Put
\[
       U=E\oplus Q,\qquad V=U\oplus(\det U)^{-1}\otimes H^{ah},
\]
where the last line is one additional summand. Then \(\det V=H^{ah}\) **on the whole base**. On the central fiber the first Chern class of the additional line is zero, and
\[
                    \operatorname{ch}(V_0)= b Z + h\exp(ae\theta)+1 .
\]
Add trivial summands if necessary to arrange rank \(r\ge4\). The integer \(b\) and the bundles here are fixed. They are not estimated by the size of a matrix chart.

Take twelve general divisors of a sufficiently high power of \(H\) on \(B\), each of class \(t\theta\). Their intersection \(X\) is smooth of dimension four. Extend the cuts over the full small analytic period graph by cohomology and base change and complete. Write \(G=V|_{\mathcal X_R}\otimes H^n\) for a sufficiently high twist on the resulting family of fourfolds. Its determinant is \(L=H^{ah+nr}\). Global generation on the central fiber gives a general matrix
\[
                            g:\mathcal O_X^r\to G_0 .
\]
We may lift this matrix over \(R\). For example, relative Serre vanishing for the ideal of the central fiber tensored with \(G\) makes restriction surjective. Here the base is local affine and \(n\) is chosen after \(V\) and the cuts. The choices allow all the following central properties at once.

* Evaluation onto the matrix fibers is surjective. Transversality gives smooth rank strata, with corank two reduced and zero-dimensional and corank three absent. The node count \(\int_X(c_2^2-c_1c_3)(G_0)\) has leading term \(r^2(r^2-1)(ne)^4t^{12}16!/12>0\). Near a corank-two point the four entries of a two by two Schur complement are relative coordinates. Thus the node moves over the entire base. The equation is locally a unit times \(z_1z_4-z_2z_3\). This reasoning works over nonreduced Artin quotients too.
* There is exactly one defect in evaluation of \(K_X L^2\) on the nodes. In the resolution of [the determinant calculation, Section 2](../../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md) tensor the sequence by \(K_X L\). The first term becomes \(K_X\). The three intermediate terms have vanishing higher cohomology by Serre vanishing, since their twist exponents grow with \(n\) as \(r-1,r,r+1\), respectively. Hence \(H^1(I_\Sigma K_X L^2)=H^4(K_X)=\mathbb C\). The local duality calculation there gives full support.
* The first \(r-4\) columns are everywhere independent, since failure has expected codimension five. The same holds over \(R\) by properness. Quotienting by their image leaves a rank-four bundle \(W\) and a map \(g_4:\mathcal O^4\to W\) with the same determinant. The kernels correspond by projection onto the last four coordinates, including on the kernel incidence. The tautological line is preserved. The divisor, all nodes and the resolution are unchanged.

In particular, if \(p:Y\to X\) is the small resolution followed by inclusion and \(\eta\) is the hyperplane class on the projective kernel incidence, then
\[
 \begin{split}
   p_*\eta &= c_2(W_0)=c_2(G_0)=q\theta^2-bZ,\\
          q&=\tfrac{e^2}{2}
              \left((ah+nr)^2-ha^2-2ahn-rn^2\right),\\
   \int_Y\eta\,p^*P_0 &=-\frac b5\,t^{12}\,12!\,161280\ne0 .
 \end{split}
\]
The first equality follows from integrating \(\eta c_4(W_0\boxtimes\mathcal O(1))\) over the projective three-space. The last uses \(P_0=5\Xi-3L_{\rm spin}^2\) and \(Z=(P_0-8\theta^2)/5\) in [the fourfold normalization](SLICE.md). Here \(L_{\rm spin}\) denotes the original invariant two-form, distinct from the line of the determinant.

## The common jets

The ring map \(A\to R\) is given by restriction to the seven hyperplanes. There is also a map
\[
                        R\longrightarrow A/\mathfrak m^7
\]
taking the common Taylor polynomial. This is well defined, since a monomial of degree at most six omits a variable and is therefore visible on at least one hyperplane. Products truncate in the same way. The composite is the ordinary quotient. Every restriction \(R\to A_i/\mathfrak m_i^7\) factors through this map.

Apply these maps to \(W,g_4\), its determinant with its line identification, and the relative critical points. This proves the joint jet assertion, not just a bound on the degree of an equation in the image. For example, fix a local trivialization of the relative space of sections of \(L\) over the full period graph, available by high twist. Normalize the determinant in a projective chart through the central section \(s\). Write \(\sigma_j\) for the first derivative of the normalized polynomial section in \(t_j\), as a class modulo \(s\). At each node the first variation of the local equation, including the motion of \(X\) and the line trivialization, vanishes at the node. These are exactly the tangent equations by the invertible Hessian. Consequently
\[
                   v\longmapsto\left(v,\sum_{j=0}^6 v_j\sigma_j\right)
\]
is a linear right inverse for the relative equisingular tangent map. On each hyperplane the six vectors are the restrictions of this very choice. At second order the critical point moves, so one must include the Hessian correction in [the tangent calculation](TANGENT.md). The relative Schur coordinates show that the corrected values vanish to all the orders claimed.

Analytic branches with the prescribed jets follow by [analytic Artin approximation](https://arxiv.org/abs/1506.04717). One way to keep the matrix is to choose a common sufficiently high generating twist on \(W\) and a basis of its direct image near the origin. Over \(R\) this gives a quotient of a fixed sum of negative polar lines. Work in the open relative Quot chart of locally free quotients, with the four sections and the isomorphism of determinant to \(L\) as extra data. These spaces are locally of finite presentation. For instance one represents homomorphisms by the relative Hom space of flat sheaves on a projective family and requires a determinant isomorphism and its inverse. Alternatively relative sections are kernels of maps of finite free modules obtained from the perfect direct image in degrees starting at zero. All data can be based on a chart over the level moduli space with the cuts as parameters. Pull its equations back along the actual convergent family of cuts and periods. On each hyperplane the formal solution over \(A_i\) solves these finitely many analytic equations. Approximate with the six period coordinates held fixed as independent variables and agreement modulo \(\mathfrak m_i^7\). This preserves the common jets. Transversality, the incidence resolution and the nonzero pairing persist near the origin. The branches need not agree at higher orders on an overlap.

## What is still missing

[Check 102](receipts/102_jets.json) counts the common coefficient ranks \(1,7,28,84,210,462,924\). There are 1,716 independent coefficients through degree six per scalar coordinate. Starting from seven branch lists of 924 each imposes 4,752 independent linear agreements. The program tests gluing and multiplication on actual polynomials. It detects a single disagreement in order three and a local smoothing term in order six.

There is one invisible monomial of degree seven, \(t_0t_1\cdots t_6\). In fact that product is zero in \(R\). The seven formal disks have dimension six, and their gluing has many extra tangent generators. In degree seven the independent branch coefficients modulo products of lower terms contribute \(7\binom{12}{5}-(\binom{13}{6}-1)=3829\) generators. Higher private terms are products of these degree-seven tuples and positive-degree coordinates. Thus the embedding dimension of \(R\) is 3,836. The right inverse above makes no assertion that those extra directions can be removed or that the relative equisingular space is smooth. A seven-dimensional image does not follow from this calculation.
