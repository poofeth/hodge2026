# Which coordinates reach the output

This is the rank analysis for the [arbitrary real coupling theorem](ARBITRARY.md). An individual site can have rank zero at many corners. The argument identifies corners and paths sufficient for the trace proof.

## Symplectic reduction and the character

For each four-coordinate site take \(n_i=4\) and \(W_i\) of real dimension \(2n_i\) with its graph symplectic form. We will also use binary sites with \(n_i=1\), two lines of slopes \(1,-1\) and equal weights. Write
\[
 W=\bigoplus W_i,\qquad K\subset W\ \text{isotropic},\qquad
 N=K^\perp,\qquad W_0=N/K .
\]
Use symplectic orthogonals. Fix a symplectic identification with the output chart, allowing an overall multiplier. In the application \(W_0\) has dimension 16. The input tuple gives \(G=\bigoplus G_i\), a Lagrangian. For a regular tuple \(G\cap N\) maps isomorphically onto its output Lagrangian. We can work in any graph chart of that output.

For precision, a quotient acts linearly on a top wedge for \(G\). Contract it by the covectors given by the symplectic pairings against a basis of \(K\), then pass the remaining wedge in \(N\) to \(N/K\). This gives zero if \(G\cap K\ne0\). On a regular output it gives the output wedge with its determinant factor. For example complete the given identification to symplectic coordinates with \(K\) spanned by the last vertical coordinates. One can do this by lifting symplectic pairs from the quotient and completing a basis of \(K\) to symplectic pairs in their perpendicular. The contraction then uses the last horizontal rows. Evaluating the remaining wedge on the first horizontal rows gives the determinant of the full horizontal projection, up to a fixed sign and volume factor. This is the graph rule in [the real trace proof](REAL.md), with restriction to the first coordinates.

Use the sum of the outer squares of these wedges with the input rank weights. It includes the normalized character after division by the horizontal mass. Changes of basis in \(K\) supply just a common positive multiplier. Quotients can be carried out in stages by extending a basis of a smaller kernel to one of the full kernel. Thus an entire group of inputs can be replaced by any other representation of its contracted sum of outer squares up to a positive scale. This statement includes the zero wedges and the corners at infinity.

In these coordinates a regular denominator at all corners means transversality to a prescribed real Lagrangian \(L\) containing \(K\). The [denominator lemma](DENOMINATORS.md) still holds with binary sites present. First choose their independent rotations so \(L\) has zero intersection with the sum of their lines. One way to see this is to reduce by one such line at a time. The current Lagrangian intersects each two-coordinate plane in at most a line by isotropy. A generic choice avoids it. After reduction a Lagrangian remains on the other coordinates. For the fixed choices of all binary labels apply the denominator lemma on the remaining sites. All these requirements are open dense, so they hold simultaneously over the finite set of tuples. The rotations preserve the entire input tensor.

## The dimension formula

For a subset \(A\) put \(n_A=\sum_{i\in A}n_i,\ W_A=\bigoplus_{i\in A}W_i\), and define
\[
               d(A)=n_A-\dim(K\cap W_A)\ \ge 0 .
\]
Write \(G_B\) for the sum of the graphs in \(B\). At a regular tuple let \(\rho(A)\) be the dimension of the projection of \(G\cap N\) to \(G_A\). Then
\[
             \rho(A)=n_A-\dim\big(K\cap(W_A\oplus G_{A^c})\big).      \tag{1}
\]
Indeed the equations defining \(G\cap N\) on \(G\) are the pairings against \(K\), independent because \(K\cap G=0\). The linear combinations that constrain just \(G_A\) are indexed by the displayed intersection. In particular \(\rho(A)\) is independent of the labels at \(A\) once the other labels are fixed.

Call a label selected at a four-coordinate site if it is one of the 16 in [the section calculation](SECTIONS.md). At a binary site both labels are selected. If every label outside \(A\) is selected, then generic rotations give
\[
                     \rho(A)=\min_{T\subseteq A^c}d(A\cup T).       \tag{2}
\]
To see this, for disjoint \(A,B\) let \(r(A,B)=\dim(K\cap(W_A\oplus G_B))\), with all unlisted coordinates zero. For \(j\in B\), project \(K\cap(W_{A+j}\oplus G_{B-j})\) onto \(W_j\). The kernel has dimension \(r(A,B-j)\). The selected graph is in general position relative to the image by item 1 of the section calculation, or by a generic line for a binary site. Hence
\[
 r(A,B)=\max\{r(A,B-j),\ r(A+j,B-j)-n_j\}.
\]
Iterating gives \(\max_{T\subseteq B}(\dim(K\cap W_{A\cup T})-n_T)\), proving (2). The same argument for one site with all other labels arbitrary shows that moving any one site to a selected label cannot lower any \(\rho(A)\).

For one site write \(k_i=\rho(\{i\})\). The projection onto \(W_i\) of \(N\cap(W_i\oplus G_{i^c})\), with site \(i\) free, has dimension \(n_i+k_i\). Its orthogonal is the projection of \(K\cap(W_i\oplus G_{i^c})\), injective on that intersection by regularity. Intersecting the free projection with a graph gives exactly the image of \(N\cap G\) on the site.

If \(k_i\ge1\), every incident step survives on this image by item 2 of the section calculation. If \(k_i\ge2\), every pair of distinct incident steps stays independent. Indeed restricting \(k_i\) dimensions to the kernel of one or two step covectors lowers the dimension by one or two, respectively. These statements include all labels at the site. The subspace used for the test depends only on the other sites.

## Remove groups with at most one output coordinate

Suppose first \(d(A)=0\) for a nonempty group. The quotient within \(W_A\) by \(K\cap W_A\) has dimension zero. Its contribution is a positive scalar by regularity, so remove the group.

For \(d(A)=1\) the quotient within \(W_A\) has two real dimensions. Its outer square sum is a positive definite two by two matrix. To prove definiteness use the regular rotations just established, within that group. At a tuple of selected labels the graph in the quotient has dimension one. Some site therefore has \(k_i=1\). Every incident step at that site survives. By the symplectic difference formula (1) in [the reduction proof](REDUCTION.md), the output line changes along such an edge. For a rank-one difference the two pulled covectors are nonzero and proportional by the inverse rank-one update. The sum of outer squares thus contains two independent lines with positive weights.

Up to a scalar, any such two by two matrix is the image of the sum for a binary site under a real determinant-one change of basis. Indeed that sum is a scalar matrix, and a positive definite matrix has a positive square root that can be normalized to determinant one. Absorb the change in the remaining real symplectic identification. This replaces the group by a single binary site. [Verifier 68](verify_68_compress.py) tests two coupled sites on a one-coordinate output. The three moments after a common division are \(116,116,14221\). Keeping only the 368 regular tuples drops \(14685/2\) from the last moment. The 826 nonzero wedges at infinity account for the difference.

Continue whenever \(d(A)\le1\), except for a singleton binary site of dimension count one. Each operation strictly decreases the number of input coordinates. The remaining system satisfies
\[
 \begin{split}
 d(A)&\ge2 &&\text{if \(A\) contains a four-coordinate site or at least two sites},\\
 d(\{i\})&=1 &&\text{if \(i\) is binary}.
 \end{split}                                                         \tag{3}
\]
Consequently when all spectators are selected, each four-coordinate site has \(k_i\ge2\), each binary site has \(k_i=1\), and every pair of binary sites has joint rank two.

## Reaching selected tuples

Call a site active at a tuple when \(k_i>0\). At such a site we can traverse the entire one-site graph, using only steps with nonzero output length, with the other labels fixed. The value of \(k_i\) is unchanged over that whole graph. On arriving at a selected label all formerly active sites are still active by the monotonicity after (2).

Starting from any tuple, change active unselected labels to selected ones. If no such move remains, let \(A\) be the inactive sites. All labels outside \(A\) are selected. If \(A\ne\varnothing\), then \(\rho(A)=0\) contradicts (2) and (3). Thus every tuple is connected to one with all labels selected. All selected tuples communicate by the same active-site changes.

This proves more than connectivity for the original arrow matrices. On any whole active fiber the one-site arrows and projectors generate the full matrix algebra on the sum of the local multiplicities, acting identically on the spectator factors. This follows from the original irreducibility and the complex matrix algebra theorem, or directly from the one-dimensional vertices and the spanning rows and columns at the two extremes. A preserved family on this fiber must be a tensor product with a fixed spectator subspace. Its relative dimension is constant along the fiber. All selected tuples have total multiplicity one. The preservation condition therefore gives either zero or the whole representation, even if the steps of output length zero are discarded.

## A rank loss that actually occurs

[Verifier 67](verify_67_gates.py) uses three four-coordinate sites. Within their sum write \(e_a,f_a\) for the horizontal and vertical basis, and \(u_a=e_a+f_a,\ v_a=-e_a+f_a\). Take \(K\) spanned by \(e_3,e_4\) on the central site, by \(u_3,u_4\) on each outer site, and by the four vectors
\[
           e_a^{\rm center}+u_1^{(a)},\qquad
          2 f_a^{\rm center}-v_1^{(a)}\qquad (a=1,2).
\]
These give an isotropic ten-space. The output has two spatial coordinates. To obtain eight, append a separate four-coordinate site reduced to two by two internal basis vectors and another site left intact. The additional sites do not change the ranks on the first three.

With integer rotations up to common scale, the central site is inactive at 3,072 of the 110,592 tuples. It has rank one at 30,720 and rank two at 76,800. Each outer site stays active, though it too can have rank one. The verifier checks all the step and pair conditions on these three sites. It uses exact zero determinants and nonzero minors modulo a prime. The unrotated extreme label has excess intersection, and changing the coefficient 2 to 1 destroys isotropy. This example explains why the individual rank-four condition in the first reduction is a substantive restriction.
