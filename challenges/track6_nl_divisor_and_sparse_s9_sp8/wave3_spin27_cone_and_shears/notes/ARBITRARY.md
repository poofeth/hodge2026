# A strict obstruction for all finite real couplings of the four-coordinate sites

Take any finite product of the rank-448 \(D_4\) characters, allowing also binary sites of the kind in [the dimension argument](CUTS.md). Use **any real symplectic change of graph coordinates and restriction to eight spatial coordinates**, with the same change on the two elliptic groups. Include the squared determinant factors in the character, with polynomial continuation at singular corners. More generally take any real symplectic quotient of the input by an isotropic kernel, with an identification of the output by a symplectic map up to a common nonzero multiplier.

The mass is positive. Write \(V\) for the output slope centered by its weighted mean in a regular presentation and \(E'\) for the normalized expectation. For any real symmetric \(C\) of size eight put
\[
 q(C)= E'\left[\operatorname{tr}\big((CV+VC)^2\big)
                        -\big(\operatorname{tr}(CV+VC)\big)^2\right].
\]
Then \(q\ge0\), and
\[
          \boxed{\displaystyle
          \sum_{C=XII,ZII,JJI,JXJ,JZJ} q(C)>0 .}                    \tag{1}
\]
In particular these couplings cannot give the centered character \(aZ\). At most four of the five active directions can be independent zero directions. The [integral pair](INTEGRAL.md) attains four. The result concerns the finite product family, even when only the numerical character is used. It does not require an arithmetic realization or an irreducible output after the real changes.

The proof below extends [the regular rank-four argument](REAL.md). In particular it removes the hypothesis that every site reaches the output in full rank. It also extends [the skew coupling theorem](REGULAR.md) beyond any prescribed symmetries of the off-diagonal blocks. The quantity \(q\) is a linear evaluation on the centered second character. For example the apparent same-copy terms in traces of squares can also be read by the determinant pairing (2) of [the real trace proof](REAL.md) on the Clifford axes. In the two-group chart the full second moments are read on one holomorphic and one antiholomorphic letter from each group. Thus the conclusion is unchanged under operations preserving the character.

## Set up the trace even with inactive sites

Use [the reductions and rotations](CUTS.md) to assume condition (3) there, all denominators regular and all the generic intersection conditions of [the section calculation](SECTIONS.md). Use the original Ext algebra for these remaining inputs. At a binary site one can take two hyperholomorphic lines with opposite slopes on a Gaussian surface, with nonzero arrows in both directions. Their degree-one Ext spaces are nonzero by the index-one computation. The square is central since the only returns are scalar top forms at that site. At the other sites use the original pencil as in [the local calculation](REDUCTION.md). A fixed change of units in the two rows can be put in the real graph map.

Let \(b\) be the sum of the original odd factors, with \(b^2\) central. Use the trace \(\tau\) of (1) in [the real trace proof](REAL.md), on this original algebra. A step of zero output length has zero weight in the edge norm. On the remaining arrows the weight is positive. The coefficient representation using these arrows alone is irreducible by the active-fiber argument of [the dimension calculation](CUTS.md). The minimum over multiplicity bases therefore still exists. In these bases set
\[
             b'=b^\natural,\quad d=[b,-],\quad d'=[b',-],
             \qquad C_0=bb'+b'b .
\]

The pulled diagonals of \(C_0\) are primitive by the minimum condition. Cyclicity gives
\(\nu_2(C_0^2)=-2\nu_2(b^2(b')^2)=0\)
by centrality of the squares. Thus the pulled diagonal blocks vanish, and any nonzero block at distinct endpoints has collapsed two-dimensional image. Here and below the norm argument in [the real proof](REAL.md) applies with a zero factor for any zero projected area. In particular
\[
                       \nu_2(C_0 y)=0
                 \qquad (y\text{ of degree two}).                    \tag{2}
\]
For a distinct-endpoint return the required top exterior factor is zero after pullback if the area is zero. This proves (2) without any conclusion about centrality of \(C_0\) upstairs.

Solve the same diagonal equation
\[
              \Lambda Z_S^*(dd'h)_{SS}=\Lambda o_S,
                   \qquad o_S=F(\{C,V_S\}).
\]
The kernel consists of scalars by the positive-length arrows. The right hand side has zero weighted trace. With \(x=dd'h\), the term \(\nu_2(x x^\natural)\) vanishes. Indeed \(x^\natural=-d'd h^*\) and \(d x^\natural=-[C_0,d h^*]\). Move \(d\) around the trace and apply (2) to the resulting terms. The mixed terms with \(o\) vanish by the same edge computation as before, with zero-length returns contributing zero. The difference has primitive pulled diagonals. This proves \(q(C)\ge0\). In the zero case we obtain
\[
 \begin{split}
 x&=d c,\qquad c=d'h,\qquad dx=0,\\
 Z_S^* x_{SS}&=o_S,\qquad
 x_{ST}=0\quad\text{at distinct endpoints with two independent steps}.  \tag{3}
 \end{split}
\]
Only (3) is used from now on.

## Separation on the selected labels

Write \(x_i\) for the degree-two part supported on site \(i\) alone, and \(x_{ij}\) for bidegree \((1,1)\). If all spectators of \(i\) are selected, (2) and (3) of [the dimension calculation](CUTS.md) give \(k_i\ge2\) for a four-coordinate site. All two-step paths with distinct endpoints at that site remain independent. Consequently the restriction of \(x_i\) to the full \(i\)-fiber is diagonal. It is \(d_i\)-closed and \(d_i\)-exact by its pure degree in (3), where \(d_i=[b_i,-]\). Apply [the local calculation](REDUCTION.md) on that fiber. It is important that this calculation uses the original equations before pullback. It gives the three possible matrices \(D_i\) in the span of \(XI,ZI,JJ\), with correction \(F(\{D_i,S_i\})\). On a binary fiber there are just two opposite scalar corrections by the ordinary local trace. These have the same expression with scalar \(D_i\).

We must keep the same coefficients as the selected spectator labels change. Fix a spectator \(j\) and an edge at \(j\) with at least one selected endpoint. Assume all other spectators are selected. First take \(i\) a four-coordinate site.

* If \(k_i\ge2\) on both ends, all incident pairs at \(i\) are independent at both ends. The possible support of \(x_{ij}\) across this edge is a matching at \(i\), and \(d_i x_{ij}=-d_j x_i\) is diagonal there. The [matching proof](REDUCTION.md) removes every entry.
* Otherwise the rank \(k_i\) drops from at least two to one. It can drop by at most one because crossing the edge changes the inverse first row by a rank-one matrix. Every incident step at \(i\) still survives at the rank-one end. The covector of the \(j\)-step cannot be proportional to that common projected line. Indeed the span of the output covectors from site \(i\) together with the \(j\)-step is unchanged across the edge by the inverse rank-one update. If the two directions coincided at the rank-one end, the rank at the other end could not increase. Thus (3) again gives \(x_{ij}=0\) across this edge.

For binary \(i\) and a four-coordinate \(j\), apply the matching argument on \(j\) with the edge at \(i\) fixed. The rank at \(j\) is at least two on both ends because both binary labels are selected. For two binary sites the joint rank is two and no collision is possible.

It follows that \(d_j x_i=0\) on every needed transition. Along a path between selected labels of \(j\) through their odd-dimensional neighbors, all multiplicities at \(j\) are one and all arrow coefficients are nonzero. The same holds for the binary transition. Hence \(x_i\) agrees across every such path, including the middle label when a path has length two. We have proved that the corrections at selected tuples are independent sums with one fixed \(D_i\) per site. No condition on \(x_i\) at a tuple of many unselected spectators is needed.

## Recovering the forms on the whole quotient

Write \(G_i\) for the rotated graph and \(R_i\) for \(x_i^t x_i-y_i^t y_i\) in the original, unrotated rows. The symbols \(x_i,y_i\) in this part denote graph coordinates. Denote the quotient by \(\pi:N\to W_0\), including the centering twist. For each zero test, (3) now gives
\[
         \pi^*(2x_0^t C y_0)=\sum_i 2x_i^t D_i y_i
             \quad\text{on } N\cap\bigoplus_i G_i                  \tag{4}
\]
at every selected tuple. We show that a quadratic form \(Q\) on \(N\) vanishing on all those spaces belongs to the span of the \(R_i\) restricted to \(N\).

First fix all selected labels except a four-coordinate site \(i\), leaving this site free. Its projection from the resulting space \(N_i\) has dimension at least six by the dimension formula. The sections of this projection by the 16 selected graphs span it. Thus \(Q\) descends to this projection. Indeed the kernel pairs to zero with the preimages of all the sections by polarization, and those preimages span \(N_i\). By [item 3 of the section calculation](SECTIONS.md) we have \(Q=t_i R_i\) on \(N_i\).

The following argument proves that \(t_i\) does not change when a spectator \(j\) changes. Fix all other selected labels and leave \(i,j\) free, giving \(Y=N_{ij}\). Write \(E_i,E_j\) for its projections to the two sites. Set
\[
              D=\operatorname{pr}_i(Y\cap\{z_j=0\}),\qquad h=\dim D ,
\]
where \(z\) denotes a vector of \(Y\). Fixing \(j\) in any selected graph leaves at least six dimensions of image at \(i\). Imposing zero at \(j\) then loses at most \(n_j\) dimensions. Thus \(h\ge2\), and \(h\ge5\) for a binary \(j\).

If \(R_i\) is nonzero on \(D\), the coefficient is determined on this common space. Otherwise, for generic rotations at \(i\), \(D\) is contained in one of the two spaces \(W_i^\pm\) of [the common zero calculation](SECTIONS.md). Indeed \(D\) was determined without using the rotation at \(i\), and the union of these two four-spaces is the common zero set. So \(h\le4\) and \(j\) is a four-coordinate site.

Suppose \(D\subset W_i^+\), exchanging signs if needed. The space \(E_i\) contains \(W_i^-\). To verify this, project \(Y\) to the pair \(W_i\oplus W_j\). The orthogonal of the projection is
\[
       \operatorname{pr}_{ij}\left(K\cap
            (W_i\oplus W_j\oplus G_{\rm rest})\right).
\]
This follows by taking the orthogonal before projection, using that the fixed spectator graphs are Lagrangian. This orthogonal is itself isotropic and contained in the projection. Hence \(E_i^\perp\subset D\), by considering vectors in the orthogonal with coordinate \(j\) zero. The two signs are symplectically orthogonal, proving the assertion.

Choose lifts \(u_1,\ldots,u_h\in Y\) of a basis of \(D\), all with zero \(j\)-coordinate. Use the polarized forms to define two linear maps on \(E_j\) by
\[
         A(z_j)_a=Q(u_a,z),\qquad
         B(z_j)_a=R_i((u_a)_i,z_i).
\]
Both are well defined because the pairings vanish when \(z_j=0\). The rank of \(B\) is \(h\), since \(R_i\) pairs the two signs perfectly and \(E_i\) contains \(W_i^-\). On each of the 16 sections of \(E_j\) we have \(A=t_i B\) with the coefficient for that label. Consequently \(A\wedge B\) is a fixed bivector times \(R_j|_{E_j}\), by the section theorem.

If \(h\ge3\), a nonzero such bivector would put the image of \(B\) in a fixed two-plane. Indeed at every point where the quadratic factor is nonzero that plane is spanned by \(A(z_j),B(z_j)\). This is impossible. If \(h=2\), each section at \(j\) has dimension at least four, since it must add at least four dimensions to \(D\) in the projection at \(i\). Hence \(E_j=W_j\). The rank of \(R_j\) is eight whereas a scalar component of \(A\wedge B\) has rank at most four, being the difference of two products of linear forms. In either case \(A\wedge B=0\). A linear map pointwise proportional to \(B\) of rank at least two is a constant multiple of \(B\), as is seen by adding vectors with independent images and then testing vectors in the kernel. Moreover \(B\) does not vanish on any whole section by general position of the selected graphs relative to \(\ker B\). These tests at \(j\) are legitimate since \(B\) uses no rotation at \(j\). This proves independence of \(t_i\) from the label at \(j\).

Subtract all these \(t_i R_i\) for the four-coordinate sites. The new form vanishes with any one such site free. By induction it vanishes with arbitrarily many such sites free, the bits still fixed. Indeed fixing one of the free sites in turn and applying the section theorem as above leaves at most a multiple of its \(R_i\). Fixing a different free site forces this multiple to vanish since the projected dimension at \(i\) remains at least six.

Finally keep all four-coordinate sites free. With other bits fixed, any one bit or any two bits project onto their entire graph coordinate spaces when freed. In fact for their set \(A\) and the other bits \(B\), the formula for \(r(A,B)\) of [the dimension proof](CUTS.md) gives zero since \(d(A\cup T)\ge n_A\) for every \(T\subseteq B\). The coordinates on the four-coordinate sites in this orthogonal calculation are zero. In a two-dimensional space a quadratic form vanishing on the two distinct lines is a multiple of \(R_i\). Surjectivity on every pair shows that the multiple is unchanged by switching any other bit, since we may set that bit to zero without constraining the first one. The same induction as above now frees all bits. This proves
\[
                       Q\in\operatorname{span}\{R_i|_N\}.           \tag{5}
\]

## The final dimension count

If all five tests vanished, positivity would give zero for their entire span. Choose lifts on a basis and extend linearly with parameter \(u\in\mathbb R^5\). Apply (5) to the difference in (4). Just as in [the rank-four proof](REDUCTION.md), the output Hamiltonian operator is then a quotient of a block sum preserving \(K\) and \(N\). In original coordinates its local forms are
\[
             \begin{pmatrix}t_i I&D_i\\D_i&-t_i I\end{pmatrix}.
\]
The output operator squares to \(u^t u\) times the identity. By the Clifford relations each local operator squares to the sum of at most four squares of linear functions of \(u\) times the identity. A binary block uses at most two squares. Constants from coordinate normalizations can be absorbed into those linear functions.

The polynomial that is the product over sites of the differences of these scalar squares with \(u^tu\) must vanish identically, because the output is a nonzero quotient. Some factor must then vanish identically. Its two quadratic forms have ranks five and at most four. This contradiction proves (1).

The result permits arbitrary finite real graph reductions, including compositions and changes of output chart. It gives no uniform gap as the number of sites increases. It does not identify a positive mixture of different products with one product, and it does not cover arbitrary new irreducible inputs.
