# Realizing the returns by irreducible arrow matrices

There is a single finite, connected system of line vertices with the full character in [the flag construction](FLAGS.md) up to scale. It has an **affine linear pencil of actual Ext arrows** \(b(c)\), irreducible for every \(c\in\mathbb C^5\), with
\[
 (b(c)^2+o_c)_{UU}=0,\qquad
 \{b(c),b(c)^\natural\}_{UU}=0.                                      \tag{1}
\]
Here \(U\) denotes a whole vertex with all its multiplicities. In particular the constant term \(b(0)\) has square zero on **all returning products**, and the moment map \(\Lambda\{b,b^\natural\}\) is zero. These are full matrix identities there. Two-step products at **different** endpoints are still required. The norm identity below gives one exact objective for those products and a way to detect a failed cancellation.

## Lines and labels

Take the subspaces and masses in [the flag proof](FLAGS.md), making the incidence graph connected. To ensure this, add complete rational flags through the initial vertices before the finite enlargement, using their representatives in the chosen chart. Each further vertex has an incident edge to a previous one. Give zero coefficient to an edge unused by the linear solution. Clear the common denominators of both masses and edge coefficients by one positive multiplier. Write the resulting masses as \(n_U\). We now work **on lines**, with multiplicity \(n_U\), using the ranks themselves as multiplicities. The vertices are distinct since their curvature matrices are distinct.

Use the common slopes \(H\otimes m(2P_U-I)\) with \(m\) sufficiently divisible and positive. Their total first character vanishes. The normalized second character is \(m^2 Z/48\). All slopes have quaternionic rank eight. A step \(e=(U,W)\) changes the spatial matrix by \(2mR_e\) with \(R_e=vv^t/(v^tv)\) for a primitive integral \(v\). Thus its complex rank change is two. Rigidified symmetric line representatives can be chosen compatibly after one further even multiplier. Indeed the discrepancy between a symmetric representative of the difference and the pullback of the desired symmetric surface line is a symmetric flat line, of order dividing two. Squaring all representatives removes these discrepancies simultaneously.

The surface quotient uses \(v\) on each of the two elliptic groups. The primitive row extends to an integral basis by elementary operations. The difference line is pulled back from the two elliptic degrees \(d,-d\) with \(d=2m/(v^tv)\), in the integral convention for slope matrices. It has \(d^2\) degree-one classes by elliptic cohomology and the product decomposition. We may and do arrange
\[
                            d^2\ \ge\ 2 n_U n_W
\]
on every edge. This uses only finitely many divisibility and size conditions.

Put \(F(R)=q^t(J\otimes R)q/2\) in the second chart. A degree-one class and a reverse class on an edge have product in the line spanned by \(F(R_e)\). This follows by pullback of the top antiholomorphic class of the surface. Also \(\Lambda F(R_e)=1\) since \(R_e\) has trace one. For orthonormal forward labels \(x_i\), the products in the two orders therefore satisfy
\[
               x_i x_j^\natural=\delta_{ij} F(R_e),\qquad
               x_j^\natural x_i=-\delta_{ij} F(R_e).                  \tag{2}
\]
The scalar is fixed by the first-degree norm formula of [the trace proof](TRACE_BOUND.md). Products are read from right to left.

## The two labels at an entry

Rescale the five parameters so that the obstruction at \(U\) is
\[
 o_c(U)=F(P_U C P_U-(1-P_U)C(1-P_U)),\qquad C=\sum c_j C_j.
\]
This uses \(\{2P_U-I,C\}=2(P_U C P_U-(1-P_U)C(1-P_U))\). The two other period coordinates have zero obstruction on these lines.

For every pair of multiplicity indices \(a\) at \(U\) and \(b\) at \(W\), reserve two orthonormal forward labels \(x,y\) of its own. Use mutually orthogonal pairs for different entries at the same edge. Set
\[
 z_e=-\frac{\sum_j c_j t_{e,j}}{2n_U n_W},\qquad
 b_{ba}=x+z_e y,\qquad b_{ab}=y^\natural+z_e x^\natural .             \tag{3}
\]
The denominator uses the cleared edge coefficients and cleared masses together. In the forward basis the coefficient of \(x\) is one matrix unit. In the reverse basis the coefficient of \(y^\natural\) is its reverse. All units on all edges are present, including at \(c=0\). Connectivity gives irreducibility. This works also for nonreal \(c\).

At \(W\) the returning square from this pair is \(2z_e F(R_e)\), supported at index \(b,b\). At \(U\) it is its negative at \(a,a\). The orthogonality in (2) kills all cross entries in each return. Summing over the other endpoint's indices leaves the signed edge coefficient divided by the mass of the endpoint in question. Now (1) follows from the two equations in [FLAGS](FLAGS.md). For the second identity in (1), the squared norms in both directions are \(1+|z_e|^2\), and their signs are opposite in the anticommutator. Contraction at distinct vertices is zero since it lands in \(\operatorname{Hom}(D_U,D_V)=0\).

## One norm to test

For real \(c\) write \(b=b(c)\), \(f=(b+b^\natural)/2\), \(g=f^\natural\). Then \(b=f-g\) and \(b^\natural=f+g\). Put
\[
             E=f^2,\qquad D=\{f,g\}-o_c .
\]
The diagonal blocks of both are zero by (1), using \(o_c^\natural=o_c\) and \((b^\natural)^2=-(b^2)^\natural\). Both are primitive by contraction. We have
\[
                     \|b^2+o_c\|^2=2\|D\|^2=4\|E\|^2 .                \tag{4}
\]
In fact \(\nu_2(o_c^2)=0\) by twice lowering the full second character. Its pairing with \(\{f,g\}\) vanishes by centrality. Since \(D^\natural=D,\ E^\natural=-g^2\), the primitive norm formula and graded cyclicity give
\[
             \|D\|^2=-\nu_2(D^2)=2\nu_2(f^2g^2)=2\|E\|^2.
\]
The three terms \(E,g^2,-D\) in \(b^2+o_c\) are orthogonal. Indeed the trace of \(f^4\) is zero by odd cyclicity. The terms with three \(f\)'s and one \(g\) cancel in the pairing with the anticommutator, and the trace of \(o_c f^2\) is zero by the same sign. Exchange \(f,g\) for the remaining pairing. The first two terms have equal norm by quaternionic conjugation. This proves (4).

At \(c=0\), choosing the ordered orthonormal pairs in (3) so that the one norm \(\|E\|\) vanishes would suffice for the full target. For fixed lines this is minimization of a continuous quartic on a compact product of spaces of orthonormal lists. There is no assertion that its minimum is zero. Arbitrary choices of labels are unsafe even when all returns have been checked.

## Independent checks

[Verifier 33](verify_33_arrows.py) uses two rational four-ray systems in a plane, one rotated by the \(3,4,5\) triangle, with relative multiplicities one and two. It works on 16 edges and 144 forward labels, checking the fractional matrix products at four parameter choices. A wrong multiplicity, reused label, and a norm change preserving the square are tested separately.

The [same receipt](receipts/33_arrows.json) tests a complete four-corner example on two independent surfaces. Use opposite degree pairs on each surface with at least two independent labels and the choices (3) at zero. Take the sum of the two odd operators on the exterior product. The square vanishes. Changing the sign of both arrows on one edge preserves every return but gives four nonzero entries at distinct endpoints. The squared norms of \(E,D,b^2\) become \(4,8,16\). The calculation uses a paired exterior basis for each two-label table (2) and the ordinary tensor sign between surfaces. The test separates the verified part of the construction from the remaining equations in the sixteenfold case.
