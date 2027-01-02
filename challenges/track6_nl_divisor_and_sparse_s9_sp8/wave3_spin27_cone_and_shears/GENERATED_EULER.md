# A linear Euler bound for a generated quotient

On the central fourfold \(X\), let \(Q\) be any torsion-free quotient of \(\mathcal O_X^N\), with \(N\) bounded. Use the classes and the normalized intersections of [the residual calculation](RESIDUAL.md). Write \(\mathcal D=\det Q,\ d=c_1(Q),\ a=\langle H^3 d\rangle\). As there assume \(\langle H^2 P d\rangle\) is bounded for some rank-one Hermitian projector \(P\), allowed to vary with the quotient. Then
\[
 \boxed{\quad \|c_2(Q)\|+\|c_3(Q)\|=O(1+a),\qquad
                         \chi(Q)\le O(1+a).\quad}                       \tag{1}
\]
There is no condition on the resolution or the singular locus of \(Q\). In particular this strengthens the upper estimate used in [the curve argument](CURVE_ESCAPE.md). We need the generality because a rank-one subsheaf removed from the preceding sheaf may itself have an ideal factor.

## A fixed positive shift

We may assume the quotient has positive rank \(r\). The proof of (2) in [the matrix estimate](RESIDUAL.md) applies directly to the effective determinant or the zero class. Thus \(a\ge0\), all \(\|d^j\|=O(1+a)\), and in the frame there the lower \(15\) by \(15\) block is bounded while the top row off the diagonal is \(O(\sqrt{1+a})\). The first diagonal entry is \(16a+O(1)\). Hence the smallest eigenvalue is bounded below, uniformly. For large \(a\) use the Schur complement of the positive first entry. Its correction to the lower block is bounded. For bounded \(a\) all entries are bounded. Thus \(d+n_0H\) is ample for a fixed sufficiently large integer \(n_0\). Indeed it has a positive Hermitian representative on the ambient torus.

Let \(Z=X\) or a smooth member of one of a fixed finite list of very ample systems on \(X\). In either dimension, for one fixed large \(n\) the lines
\[
             K_Z(nH)\otimes\mathcal D^j|_Z,\qquad j=0,1,2
\]
are generated and have no higher cohomology. Here \(K_Z\) is the canonical bundle. Use Kodaira vanishing also after subtracting up to four copies of \(H\), taking \(n>2n_0+4\), then use the hyperplane sequence inductively to get generation at each point. Their Euler characteristics are \(O(1+a)\) by Riemann-Roch and the power bounds. All intersections on a fixed type of \(Z\) use fixed classes on \(X\).

## Restriction to two equations

As in (3) of the residual calculation take \(r-1\) general sections:
\[
             0\longrightarrow\mathcal O_X^{r-1}
                 \longrightarrow Q\longrightarrow\mathcal I_T\mathcal D
                 \longrightarrow0 .
\]
There is no rank loss in codimension one by the dimension count on the bundle locus. The quotient has depth at least one at points of codimension at least two, by the depth lemma using depth at least one of \(Q\) and at least two of the free source. Thus it is torsion-free. The ideal is allowed embedded components. Choose two general generators in the space of sections of \(\mathcal I_T\mathcal D\). They have no common divisor since the linear system has none. Their complete intersection \(C\) is empty or has pure dimension two. It contains \(T\), and \([T]_2=c_2(Q)\), the surface cycle with generic lengths. In particular \(0\le[T]_2\le[C]\) as cycles. This gives the second class bound by the degree of \(d^2\). When \(C\) is empty the rest follows from the sequence and the power bounds.

Take \(Z=X\) or a general cut as above. Restrict the sequences and denote the intersections by \(C_Z,T_Z\). All such restrictions are ordinary exact restrictions, since a general equation avoids the associated points of the finitely many sheaves. On \(C_Z\) put
\[
                       U=\mathcal I_{T_Z/C_Z}\mathcal D .
\]
It is a subsheaf of \(\mathcal D|_{C_Z}\) and a quotient of \(\mathcal O_{C_Z}^N\). With \(j=\dim C_Z\), equal to two or one, we have
\[
 \begin{split}
     h^0(U)&\le h^0(\mathcal D|_{C_Z}),\\
     h^j(U)&\le N h^j(\mathcal O_{C_Z})
                 =N h^0((K_Z\otimes\mathcal D^2)|_{C_Z}).
 \end{split}                                                            \tag{2}
\]
The inequality in the second line follows from the dimension of the kernel of the surjection. The equality is duality and adjunction for a projective complete intersection, valid with multiplicities.

Both spaces of sections on the right are bounded by \(h^0((K_Z(nH)\otimes\mathcal D^2)|_{C_Z})\). Multiply by a general section of \(K_Z(nH)\otimes\mathcal D\) or of \(\mathcal O_Z(nH)\), respectively, avoiding the associated points. The last dimension is \(O(1+a)\) by the two-equation Koszul resolution and the fixed shift already proved. Thus \(\chi(U)\) is bounded above by \(O(1+a)\) on the surface, and in absolute value by \(O(1+a)\) on the curve. Finally
\[
 \chi(Q|_Z)=(r-1)\chi(\mathcal O_Z)
            +2\chi(\mathcal O_Z)-\chi(\mathcal D^{-1}|_Z)+\chi(U).
\]
This proves the assertion on \(\chi(Q)\) and the absolute bound for its restrictions.

## The third class

For any of the fixed very ample cutting classes \(J\) we have \(|\int_X Jd[T]_2|=O(1+a)\). Indeed the same integral with \(d+n_0H\) in place of \(d\) is nonnegative and bounded above by the integral against \([C]=d^2\), and the shift term is bounded. On a cut of class \(J\) the third character is
\[
             \operatorname{ch}_3(Q)=
                   (d^3-3d c_2(Q)+3c_3(Q))/6
\]
after restriction. Apply Riemann-Roch there using the estimates just proved. We get \(|\int_X J c_3(Q)|=O(1+a)\). Choose finitely many very ample classes spanning the real divisor space. These tests suffice by hard Lefschetz and the divisor theorem for rational \((1,1)\) classes. In detail \(H^2:H^2(X)\to H^6(X)\) is an isomorphism taking the divisor space onto the span of rational \((3,3)\) classes, and the divisor pairing with \(H^2\) is nondegenerate. This finishes (1).

[Check 162](receipts/162_generated.json) uses a one-direction family with a growing off-diagonal entry. It tests the lower spectral bound, both dimensions of the Koszul estimate and the top cohomology step on a nonreduced complete intersection. A second growing direction changes the degree of the Euler estimate.
