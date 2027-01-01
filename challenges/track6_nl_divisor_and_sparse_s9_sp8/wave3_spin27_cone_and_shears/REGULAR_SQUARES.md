# At least 138 distinct regular slopes in each component

Assume the hypotheses of [the regular incidence equations](INCIDENCE.md), including irreducibility before the critical inverse and nonzero equality at the inverse. In **each** component of regular squares there must be at least **138 different regular graph matrices**. This lower bound counts neither pole vertices nor multiplicities. The argument needs only the local support equations and the local separation of the active arrows. An additional consequence is that every minor of the four by four graph matrix, including the constant, must remain linearly independent of the others on the component.

Use \(D=A-\bar A\) at a regular vertex. Call the real span of the four \(C\)'s the Clifford space \(\mathcal C\). Its nonzero members are invertible. For a row pole through this vertex, say its direction is \(u\). The incident cluster gives other vertices
\[
                              D+u x^t
\]
where the differences \(x\) span all four dimensions. Indeed this follows immediately from the last two equations of (1) in [the incidence proof](INCIDENCE.md) on that cluster. These moves stay in the component because the cluster is connected by regular links. Any pair in the cluster can be used for a move, even if connecting them requires several links. We call a matrix a neighbor for the counts below when the difference has rank one. This is a count on the matrices.

## How many row projectors are necessary

Write \(f(y)=D^t y\), using quaternion coordinates. The row equation requires all
\[
                     T_C(D)=\tfrac12(CD^t+DC^t)
\]
to be in the span of the incident \(uu^t\). On vectors \(y,z\) their four pairings, up to a common factor, are the coordinates of
\[
                    B(y,z)=y\,\overline{f(z)}+z\,\overline{f(y)} .
\]
This follows from the Euclidean pairing with the four left multipliers. For \(D\ne0\) the directions must span four-space. Otherwise a common normal \(y\ne0\) has \(B(y,z)=0\) for all \(z\). First use \(z=y\), then arbitrary \(z\), to get \(f=0\).

We need two facts.

**First**, for \(D\notin\mathcal C\) we may discard all row directions along which a move to a Clifford matrix is possible and the others still span four-space. There can be at most one discarded direction. Two Clifford matrices each at rank distance one from \(D\) differ by rank at most two and hence are equal. Write \(D=L+u a^t\) for this possible exception, with \(L\in\mathcal C\) and \(a\ne0\). If a nonzero \(y\) kills all other directions then \(y^t u\ne0\). Take nonzero \(z\perp y,u\). The projector expansion gives \(B(y,z)=0\). The Clifford part of \(B\) vanishes by orthogonality, but the rank-one part is \(z\bar a (u^t y)\ne0\). This proves the assertion.

**Second**, for \(D\notin\mathcal C\) at least six of the row projectors are linearly independent. Suppose the span uses four independent directions \(u_0,\ldots,u_3\) and at most one further direction \(w\). This is sufficient to test a span of dimension at most five by extending the first four projectors to a basis. Put \(w=0\) if there is no fifth. On the dual basis \(y_i\) of the four directions, rescaled so \(y_i^t w\) is 0 or 1, all the off-diagonal values of \(B(y_i,y_j)\) are therefore 0 when either index has zero pairing, and a common quaternion otherwise.

If there is a zero pairing put it at index zero. Then \(f(y_0)\ne0\), since otherwise all \(f(y_i)=0\) by the cross equations. When all pairings are 1, choose index zero with \(f(y_0)\ne0\). Write the four vectors as \(y_0 v_i\), with \(v_0=1\). Put
\[
                 G(v)=\overline{f(y_0 v)}\,\overline{f(y_0)}^{-1}.
\]
The normalized pairings are \(v_i G(v_j)+v_j G(v_i)\), since we have applied one common nonzero multiplier on each side. We show \(G(v)=\bar v\). This gives \(f(y_0 v)=f(y_0)v\) and hence \(D\in\mathcal C\).

When index zero has zero pairing, \(G(v_i)=-v_i\) for \(i=1,2,3\). With a second zero pairing the anticommutators of that vector with the two remaining ones vanish. Two nonzero quaternions with zero anticommutator have zero real parts, since conjugation of one by the other negates it. If only index zero has zero pairing, the three anticommutators among \(v_1,v_2,v_3\) coincide. Subtracting in pairs shows each \(v_i\) anticommutes with the difference of the other two. Thus in either case all three are purely imaginary and \(G\) is conjugation.

In the remaining case denote the common normalized value by \(b\). We have \(G(v_i)=b-v_i\) for \(i>0\) and
\[
                   (v_i+v_j-1)b=v_i v_j+v_j v_i\quad(1\le i<j\le3).
\]
Subtract to get \(b=v_i+d^{-1}v_i d\) for \(d\) the difference of the other two. Thus the \(v_i\) have the same real part \(r=\operatorname{Re}(b)/2\), so \(d\) is imaginary. Conjugation by \(d\) fixes its axis and negates the transverse imaginary plane. The imaginary part of \(b\) must therefore be parallel to every such difference. They are not all parallel by independence. Hence \(b=2r\) and again \(G\) is conjugation.

Six suffices for this local projector condition. For \(D=\operatorname{diag}(1,1,1,3)\) the six directions \(e_i\pm e_4\) for \(1\le i\le3\) give the diagonal matrix and three symmetric off-diagonal entries needed for all \(T_C(D)\). [Check 120](receipts/120_squares.json) tests this example, all six deletions, and the normalized quaternion calculation.

## Independence of the minors

By the covariance there are vertices outside \(\mathcal C\). Suppose a linear combination \(F\) of minor functions of \(D\), including the constant, vanishes at every such vertex. Along \(D+u x^t\) each minor is affine in \(x\), by alternating multilinearity. For each direction retained in the first fact above there are four independent \(x\)'s giving other vertices outside \(\mathcal C\). Thus the derivative in that direction vanishes for all \(x\). The directions span, so **every** first derivative vanishes at every vertex outside \(\mathcal C\). Such derivatives are again linear combinations of minors. Iteration gives every derivative zero at a point, so \(F=0\) as a polynomial. The minors are independent polynomials by their different row and column sets. The counts by degree are \(1,16,36,16,1\), with sum 70.

We can choose a vertex \(A\) of rank distance at least two from every Clifford matrix, where rank distance means \(\operatorname{rank}(A-L)\). Here \(A\) and \(B\) below name **centered** matrices \(D\). Otherwise every vertex is within distance one of a unique Clifford matrix. The Clifford matrix would agree along each link by the triangle inequality, since distinct ones have distance four. This would make all the two-minors of the difference with a fixed matrix vanish, contradicting independence. We may further choose a vertex \(B\notin\mathcal C\) at distance four from \(A\), since \(\det(D-A)\) is a nonzero linear combination of minors.

## Counting the first two distances

At either base vertex choose six independent row projectors, starting with four directions spanning four-space. For each direction \(u\) choose four independent differences \(x\) in its cluster. These give 24 distinct first neighbors. The two sets including their own centers are disjoint, giving 50 vertices.

At \(A\) all 24 chosen neighbors \(p=A+u x^t\) are outside \(\mathcal C\). At each \(p\) choose six independent row projectors including the arrival direction \(u\). For each of the other five directions \(k\) choose three differences \(y\) independent modulo \(x\) in its cluster. This gives
\[
                   S=A+u x^t+k y^t,\qquad \operatorname{rank}(S-A)=2 .
\]
There are 360 chosen paths and their endpoints lie outside the two sets already counted. The 15 endpoints for one \(p\) are distinct.

For fixed \(S\), its difference from \(A\) has image a plane containing \(u\), and transpose image a plane containing \(x\). A plane contains at most three of the six chosen directions, since their symmetric squares are independent. For each such direction it contains at most two of its four \(x\)'s on the transpose side. Thus at most six paths reach \(S\), and at most four unless the image contains a triple.

There are at most two coplanar triples among the six directions. Two different triples share at most one direction. If two are disjoint there is no third. If two share a direction they span three-space on five of the lines. A third would have to use the sixth line and two of the previous lines, putting all six in three-space. The [finite check](verify_120_squares.py) enumerates the possible intersection patterns.

For one triple its plane can receive at most \(3\cdot4\cdot2\cdot3=72\) paths. Indeed for a fixed \(p\) over one of its three \(u\)'s, at most two of the five additional \(k\)'s can lie in that plane because their squares together with \(uu^t\) are independent. Thus at most 144 of the 360 paths have a possible multiplicity above four. We obtain at least
\[
                         144/6+(360-144)/4=78
\]
distinct vertices at distance two from \(A\).

## Ten further vertices on the other side

Put \(M=A-B\). Start at \(B\) and use the 24 already chosen \(p=B+u x^t\). We seek endpoints \(S=B+u x^t+k y^t\) of distance two from \(B\) and distance **greater than two** from \(A\). For a chosen \(k\) independent of \(u\), take three \(y\)'s independent modulo \(x\). With \(U=(u,k)\) and \(V=(x,y)\), the condition \(\operatorname{rank}(M-UV^t)=2\) would force \(V^t M^{-1}U=I_2\). Indeed its nullspace corresponds to the one-eigenspace of this two by two matrix by applying \(M^{-1}U\). Thus for \(\ell=M^{-t}x\) either of the following gives all three desired endpoints,
\[
                    \ell^t u\ne1,\qquad\text{or}\qquad \ell^t k\ne0 .   \tag{2}
\]

For fixed \(u\), suppose \(B^t\) does not vanish on \(u^\perp\). Then none of its \(p\)'s is zero. Its row directions therefore span four-space. If no \(k\) independent of \(u\) gives (2), we must have \(\ell^t u=1\) and \(T_C(p)\ell\) in the line \(u\) for every \(C\). In particular for \(z\in u^\perp\) we have
\[
               \ell\,\overline{B^t z}+z\,\overline{A^t\ell}=0 .         \tag{3}
\]
This uses \(p^t z=B^t z\) and \(p^t\ell=B^t\ell+x=A^t\ell\). It makes \(B^t\) injective on this three-space. Further, two independent \(\ell,\ell'\) cannot satisfy (3). Otherwise left multiplication by \(\ell'\ell^{-1}\) would equal one fixed right multiplication on all \(z\in u^\perp\). Divide by one nonzero solution \(z_0\) on the right. Then all \(z z_0^{-1}\) commute with \(\ell'\ell^{-1}\). The centralizer of a nonreal quaternion is two-dimensional by the vector cross product, whereas these vectors span three-space. This proves that at least three of the four chosen \(p\)'s in this direction can supply three desired endpoints each.

If \(B^t\) vanishes on \(u^\perp\) for one direction, \(B\) has rank one. For the five others the restriction has rank one and (3) is impossible. They supply at least \(5\cdot4\cdot3=60\) paths, giving at least ten endpoints by the same multiplicity bound of six.

Otherwise select exactly three successful \(p\)'s per direction and three endpoints for each, for 54 paths. Nine endpoints would require multiplicity six at every one. Such an endpoint receives exactly two paths from each contributing direction, since at most three directions and at most two choices per direction are possible. But each selected direction supplies nine paths, an odd number. Thus at least ten endpoints occur in this case too. These are disjoint from the first 50 and from all 78 counted at distance two from \(A\).

This proves \(50+78+10=138\). [Check 120](receipts/120_squares.json) verifies the capacities, the parity argument, the projection criterion and the quaternion identities on explicit examples. The proof gives a necessary condition with arbitrary weights and matrix labels. It does not produce an equality case at this size.
