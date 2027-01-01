# Five directions would have to fit in four

There is a strict obstruction for a coupled product of **any finite number** of the rank-448 sites, including arbitrary internal shifts in the regular setting described here. The obstruction uses the arrows. An estimate on the two derivatives at a particular coupling would give less information.

Take the actual split product arrows through the construction below. If each of the four-coordinate sites still projects with rank four at every corner, the output cannot have five independent active directions. In particular its centered second character cannot be a positive multiple of \(Z\). There can be at most six simultaneous directions, counting the two automatic ones. Different sites are allowed to have collinear projected steps.

## Scope of the result

Use \(m\ge2\) factors of [the original subtorus construction](../w2_t1_astra_residual_spin27_q1_b4_and_x4_gysin/FIVEPLANE.md) in its projectively flat form. At one site the 48 labels are the subspaces \(U\) there, with \(S=2P_U-I\) in four spatial coordinates. There are two copies at each extreme and one at the other 46 vertices. Use the pencil at \((1,1,1,1)\) or \((1,3,4,5)\), or a specialization satisfying the same local tests below. Scalar rescaling of all arrows at a site is harmless. Use the external product on \(4m\) spatial coordinates with arrows the sum of the odd factors.

Allow invertible changes of graph coordinates by real rational spatial congruences, twists, regular Fourier inversions and common covers, with the usual changes of rank. At a regular inversion all intermediate slopes have invertible denominators. Use the two elliptic groups in the symmetric chart, with the same spatial coordinates on both. Signs and scales can be absorbed in the choices of units. Restrict once to eight spatial coordinates, after passing to split lines. Allow centering. The argument also applies if a trivial auxiliary space was used to implement the same linear graph reduction, provided the inverse operations and the arrow pullback have the stated properties. The needed geometric hypotheses are as follows.

1. The full product is retained through the covers, allowing decomposition into copies of simple coefficient systems with the same rank proportions. One can use just one such copy for the character. We use the full system to take traces and descend by deck transformations.
2. The projected system on each simple component is irreducible and has central square of zero \(\mathcal Q\) as in [the norm argument](TRACE_BOUND.md). This includes square zero and the curved equation along a retained direction. Distinct ambient tuple lines must be distinguishable on restriction. They may have the same projected slope.
3. For each corner, transport the eight-dimensional graph of the output back to the original product of the site graphs. Its projection onto **each** of the input four-dimensional graphs is surjective.

The last condition is a finite set of matrix rank tests. For example, in a single inverse of the stacked input \(S\) with shift \(K\) followed by a restriction matrix \(U\) with eight columns, the tested matrices are the four-row blocks of \((S+K)^{-1}U\). It is enough to test them on all choices of input labels. The result does not require a rank-eight test on any pair of blocks.

For clarity, these conditions occur in actual systems. For a general regular transformation let \(X_S=a+bS\) be its first graph row. The slope difference of two outputs before restriction is up to a common scalar
\[
                   X_S^{-t}(S-T)X_T^{-1}.                          \tag{1}
\]
This follows by substituting the two graphs in the symplectic pairing, or by the inverse difference formula on each elementary operation. The last condition says the blocks of \(X_S^{-1}U\) are onto. Thus every individual arrow remains of spatial rank one and the restricted rows for two distinct tuples differ by (1), since the original differences are block diagonal. A generic translation before restriction distinguishes the finitely many tuple types, including avoidance of a prescribed finite set of flat torsion differences. Pullback then preserves irreducibility, since it is injective on each of the arrow spaces. See [the four-site example](COUPLED.md) for this last argument. The square condition is preserved, for example, by twists anticommuting with the chosen generator and maps intertwining the generators as in [the return](RETURN.md).

We will use the following consequence of these hypotheses. If all five active lowerings annihilate the centered second character in the equality case of the trace bound, then for each active symmetric \(C\) in the span
\[
       XII,\quad ZII,\quad JJI,\quad JXJ,\quad JZJ
\]
there is a solution on the projected system of
\[
     [b,c]=F(CV+VC),\qquad c=[b^\natural,h].                         \tag{2}
\]
Here \(V\) is the centered output slope at each vertex, \(h\) acts only on multiplicities, \(F(B)=q^t(J\otimes B)q/2\), and brackets are graded. To see this, use (5) of [the norm argument](TRACE_BOUND.md) in balanced bases. Every individual obstruction has zero norm after removing its exact part. This follows either by summing or by applying the lowering twice to the second character. The sign of \(h\) absorbs the sign of the obstruction. The bases can be balanced separately on the irreducible summands. It is enough to assume (2) for the five directions. For an irreducible square-zero presentation with the target character it follows automatically.

## Lift the correction to the product

First lift \(c\) as a cohomology class to the ambient split lines. A nonzero arrow between two of those lines is supported on a single spatial covector, hence on the quotient to a product of two elliptic curves. In fact the difference has degree of opposite signs on the two elliptic groups of this quotient. Vanishing of the flat part along the connected kernel is necessary by restriction to its fibers. Splitting up to isogeny and using the index-one calculation shows that all its degree-one cohomology is pulled from the quotient. Equivalently one can use the quotient with connected fibers directly. Scalar quotients have no degree-zero cohomology in this index.

The natural conjugate of an arrow also pulls back. On forms the restriction commutes with the real quaternionic operator, and the horizontal metric on this two-dimensional quotient changes by a single scalar. Harmonic forms on the quotient remain harmonic on pullback, as one can see by splitting the flat universal cover orthogonally. Thus (2) uses only restrictions of ambient classes. Constant changes of bases and multiplication by \(h\) can use arbitrary matrices on the multiplicity spaces of those same tuples. This is why no surjectivity assertion for all projected Ext classes is needed. In particular \(c\) can be lifted with support only on actual edges.

Write \(x=[b,c]\) upstairs. If two distinct endpoints are joined in two steps, their original difference has spatial rank two. Its image at an endpoint is spanned by the two step covectors in that graph chart. On a single site this follows from the reflection formula, since the two consecutive projections differ in independent directions. For two different sites this is the direct sum of the two rank-one changes. Formula (1) transports that image. When the two-dimensional image stays two-dimensional on restriction, pullback is injective in degree two between these endpoints. Indeed the quotient is now a product up to isogeny of four elliptic curves, and the index is two. The lowest nonvanishing cohomology pulls back injectively by an isogeny and a projection, using trace and a section on a splitting cover. Therefore \(x\) has zero block at such distinct endpoints by (2).

In particular there are no off-diagonal blocks from two steps on one site. The remaining possible blocks change one edge on site \(i\) and one on site \(j\). They can be nonzero only if the two projected covectors are proportional. This condition is independent of which corner of the two-edge square is used. In fact the space of the two changes is the same original two-space at all four corners. In (1) its transformed image is unchanged when passing to a neighbor. For a rank-one change \(T-S=\lambda v v^t\), the first graph row changes by \(\lambda b v v^t\). The two inverses differ by a rank-one map with row \(v^tX_S^{-1}\), giving the same transformed two-space if it contains \(v\) before transport.

Now undo the operations before restriction. At a common isogeny average \(c\) over the finite deck group and descend. The arrows being used are pulled back. Averaging preserves every stated zero between tuple labels. It preserves the normalized multiplicity trace of every diagonal block because the deck action on scalar cohomology is trivial. At a regular Fourier equivalence use the inverse equivalence, with the common shifts canceled. A diagonal block on a simple projectively flat factor is scalar cohomology tensored with multiplicity endomorphisms. Indeed its endomorphism bundle splits on a cover into flat trivial lines and only the scalar endomorphism is invariant on the simple factor. Thus on its normalized trace the inverse equivalence just undoes the scalar congruence of [the inverse transformation](RETURN.md). At each stage this statement can also be checked by splitting on a further cover. The resulting changes of normalized traces depend on the vertex slope only. Taking a trace before undoing the next step therefore loses none of the diagonal information required by (2).

This gives a class \(x=[b,c]\) on the original product, with the stated zero pattern. Its diagonal normalized traces transport and restrict to the right side of (2). All references below to the product use this original cohomology, where Künneth decomposition holds literally.

## Why collisions cannot hide mixed corrections

Write \(d_i=[b_i,-]\) on the \(i\)-th factor. The \(d_i\) anticommute and square to zero by centrality of the original squares. Thus \(\sum d_i x=0\). The degree-two term \(x_i\) using only site \(i\) is diagonal in the vertex labels. A mixed term \(x_{ij}\) can occur only on the two-edge blocks just described. Fix a directed edge at \(j\) and all remaining labels away from \(i\). As a degree-one cochain at \(i\), the support of this part of \(x_{ij}\) is contained in a **matching**. At any vertex of \(i\), two different incident edges give independent covectors after projection by condition 3. At most one of them can lie on the projected line of the fixed edge at \(j\).

The identity \(d_i x_{ij}+d_j x_i=0\) in bidegree \((2,1)\) says that this cochain has differential diagonal at \(i\). Such a cochain vanishes. Here is the short proof.

Each directed edge on the original site between simple factors has one-dimensional Ext in degree one. Before the subtorus transform the two supports meet in a connected product in codimension one in each, with trivial excess bundles. The one-equation Koszul resolution gives the asserted dimension. The product along any two steps with distinct endpoints is nonzero on the simple factors. It is the product of the two independent normal equations at the identity as in [Wave 2, Section 2](../w2_t1_astra_residual_spin27_q1_b4_and_x4_gysin/FIVEPLANE.md). Additional multiplicities act by ordinary matrices. One may take arbitrary scalar components of all spectator coefficient spaces.

Suppose a nonzero entry of the cochain goes from \(u\) to \(v\). If \(v\) has multiplicity one, then for every neighbor \(w\ne u\) of \(v\), following that entry with \(b_{wv}\) gives a nonzero product. No other cochain entry goes out of \(u\). Cancellation is possible only through a matching edge between \(w\) and a neighbor of \(u\) other than \(v\). Different \(w\)'s need different neighbors. The reverse argument uses precomposition at \(u\) if it has multiplicity one. Thus if both endpoints have multiplicity one, their graph degrees must agree.

There are six planes of degree four. Their 24 incidences are with lines or hyperplanes of degree six, all with multiplicity one. These edges are excluded. Every line and every hyperplane is incident with one of those six planes. Every remaining edge has a line or hyperplane at one end. Compose on that end towards the special plane. Cancellation now needs an already excluded edge. This also covers the extremes of multiplicity two. [Verifier 61](verify_61_matching.py) checks the 768 unordered two-step choices and the two eliminations. It leaves all four edges of an ordinary square as a control.

It follows that \(x_{ij}=0\) for every pair. The identity in bidegree \((2,1)\) now gives \(d_j x_i=0\) for every \(j\ne i\). At degree zero on site \(j\), this kernel consists of the scalars by the original irreducibility. Consequently \(x_i\) acts by the identity on every other site and depends only on its own label. It is \(d_i\)-exact there by taking any normalized partial trace on the other degree-zero factors of \(c\). This establishes the separation used next.

## The local calculation

On a single site represent \(x_i\) by spatial symmetric matrices \(H_U\) with entries in the endomorphisms of each vertex multiplicity. In fact a diagonal product returns along one edge. By the quotient surface calculation its form is a multiple of \(F(vv^t)\) for the step covector \(v\). This proves the representation and the first of the following three conditions.

1. Each entry belongs to the span of the incident \(vv^t\).
2. Restrict \(H_U\) and \(H_W\) to \(v^\perp\) on an edge. These restrictions intertwine the multiplicity matrices of the arrow in either direction. Indeed this is \(d_i x_i=0\), since multiplying the degree-one class by scalar forms restricts them to the kernel of the quotient. It can be checked on split lines by the index-one Künneth formula.
3. The sum of the traces of \(H_U\) weighted by the **rank per copy** is zero by graded cyclicity.

The linear system starts with \(10(46+2\cdot 4)=540\) unknowns. [Verifier 59](verify_59_local.py) finds dimensions 344, 8 and 4 in succession, for each pencil choice. The modular calculation gives upper bounds. The first dimension also follows from the individual incident spans. The last two attain the bounds on the explicit scalar matrices
\[
 H_U=P_U A P_U+(I-P_U)B(I-P_U),\qquad
               A,B\in\langle I,XI,ZI,JJ\rangle .
\]
For the third condition take \(B=-A\). The verifier checks these spaces over the integers. With \(S=2P_U-I\), the last four expressions span \(\{A,S\}=AS+SA\).

The scalar option \(A=I\) is excluded by one more trace. The class with entries \(F(S)\) commutes with the arrows because differences on an edge are supported on the step. Pair it with the exact class \(x_i\). The trace vanishes. On \(\{A,S\}/2\) this pairing, with the sign convention in [the axial test](AXIAL.md), is \(12/7,0,0,0\) on the four ordered axes just listed, by [receipt 59](receipts/59_local.json). We have proved the necessary local form
\[
             H_U=\{D_i,S\},\qquad D_i\in\langle XI,ZI,JJ\rangle.        \tag{3}
\]

## Recover the quadratic forms before restriction

Use a real symplectic space \(W_i\) of dimension eight on each site, with coordinates \(x_i,y_i\) of length four and standard symplectic matrix \(J\otimes I_4\). The site graph is \(G_i=\{y_i=S_i x_i\}\). The output space \(W_0\) has two rows of length eight. Undo the graph operations before restriction. Their linear maps preserve the alternating pairings up to nonzero factors. Take the direct sum \(W\) of the sites with the corresponding symplectic form, allowing a fixed nonzero multiplier on each summand. Restriction is described by a coisotropic subspace \(N\subset W\) and a quotient \(\pi:N\to W_0\) with kernel \(N^\perp\), the symplectic orthogonal. For restriction to an injective matrix \(U\) this is the elementary construction \(x=U x_0,\ y_0=U^t y\). Twists and changes of graph coordinates transport this description. Include centering in the final graph coordinates.

The spaces
\[
             Z_{\boldsymbol S}=N\cap\bigoplus_i G_i
\]
have dimension eight and map isomorphically to the respective output graphs. They project onto every individual \(G_i\) by condition 3. On them (2) and (3) give equality of quadratic forms
\[
               \pi^*(2x_0^t C y_0)=\sum_i 2x_i^t D_i y_i .            \tag{4}
\]
Indeed on the graph \(2x^t D y=x^t\{D,S\}x\). On passing through an inversion a spatial two-form is changed by the inverse congruence, up to a common nonzero scalar. That is exactly restriction along the first row of the graph map. Twists and spatial congruences obey the same rule. A common scale has been absorbed into (3).

We need the kernel of restriction from quadratic forms on \(N\) to this finite list of spaces. It consists precisely of the span of
\[
                         R_i=x_i^t x_i-y_i^t y_i .                   \tag{5}
\]
First, on one full \(W_i\) this is the only such form up to scale. Change coordinates to \(x+y,x-y\) so that the graphs become \(U\oplus U^\perp\). The extreme graphs remove both pure diagonal blocks. The mixed matrix must preserve every listed root line by transpose. It is scalar, as also checked by a rank-15 minor in [59](receipts/59_local.json).

Here is the extension to \(N\). Fix all sites but \(i\). Leave \(i\) free and intersect the prescribed other graphs with \(N\), obtaining \(N_i\). Its projection to \(W_i\) is onto, since the images include every \(G_i\), in particular the two extreme ones. On \(N_i\) the form vanishes on the inverse images of all \(G_i\). It descends to \(W_i\), since the common kernel pairs to zero with a spanning set by polarization. Thus the form equals \(t_i R_i\) on this space. The coefficient \(t_i\) is unchanged if one of the other sites moves to a neighboring graph. The two spaces intersect in codimension at most one in either, so their common image in \(W_i\) has dimension at least seven. The nondegenerate form \(R_i\) cannot vanish there. Connectivity gives one \(t_i\) for each site.

Subtract the sum of these forms. The remainder vanishes when any one site is free and the rest fixed. Induct on the number of free sites. With at least two free sites, designate one of them \(i\). Fixing \(i\) in any graph gives zero by induction. The same descent argument then writes the remainder as a multiple of \(R_i\) on the space in question. Fix a different free site instead. The projection onto \(W_i\) remains onto and the remainder vanishes there too. The multiple is zero. This proves (5) on the whole of \(N\). The argument applies over the complex numbers as well.

## The contradiction

For a hypothetical solution in all five active directions choose the corrections for a basis and extend linearly in the five coordinates \(u\) of \(C\). By (4) and (5) the pullback of the output quadratic form is the restriction to \(N\) of a block sum with site matrices
\[
             H_i(u)=
             \begin{pmatrix}t_i(u)I&D_i(u)\\D_i(u)&-t_i(u)I\end{pmatrix}.
\]
All entries are linear in \(u\). Convert symmetric forms to endomorphisms with the inverse symplectic form. Since the restricted form is pulled back from the quotient, the endomorphism preserves \(N^\perp\) and \(N\). Its action on \(N/N^\perp\) is the output one. More explicitly, pairing its value on \(N^\perp\) against \(N\) gives zero, and the Hamiltonian identity then gives preservation of \(N\). Thus the spectrum on the quotient occurs in the ambient spectrum.

After absorption of fixed nonzero normalization factors, the output operator squares to \((u^tu)I\). Each site operator squares to the identity times the sum of the squares of **four** linear forms in \(u\), the coefficient of (5) and the three coefficients of (3). These statements follow by direct multiplication from the Clifford relations. Consequently the polynomial
\[
               \prod_{i=1}^m\left(u^tu-\sum_{k=1}^4 l_{ik}(u)^2\right)
\]
would vanish identically. Some factor must vanish identically. The first quadratic form has rank five and the sum in that factor has rank at most four. This contradiction proves the assertion.

## Finite tests and limitations

[Verifier 60](verify_60_projection.py) checks the Clifford matrices and two explicit reductions. It also tests the number of possible lifted directions by comparing the nine or twelve columns of (3) with the five output columns. Fourteen tuples suffice to certify the indicated upper bounds by modular minors. They already span the predicted symmetric squares on \(N\), of dimensions 207 and 296 after removing (5).

* For three sites take a stacked inverse of \(\operatorname{diag}(S_i)+B/100\), with upper off-diagonal blocks \(JX,JZ,JX\) in \(B\), lower ones their transposes, and zero diagonal. Restrict by the three block rows \((I,0),(0,I),(I,I)\). The perturbation norm is at most \(2/100\). The change of each two-row projection from its unperturbed value is at most \(2\cdot2/98<1/2\), whereas the unperturbed least singular value exceeds \(1/2\) by the two by two triangular matrices. This proves regularity and the rank condition for all tuples. The first three directions lift and the linear test allows only those three.
* For four sites take two copies of [the regular rotation](ROTATION.md). Restrict by \((I,G)^t\) in block-row notation, using the Cayley rotation \(G=(-13I+2(JII+2ZIJ+3XIJ))/15\) in last-bit-first order. It commutes with the first four active matrices. Each pair individually has invertible first row. The [receipt](receipts/60_projection.json) verifies no shared ray between the two sets of 9,520 reduced step directions modulo the prime, checking all 27,648 directed steps per pair. This covers all \(48^4\) corners. The linear test allows four directions. Using identical projections instead produces shared directions. The matching argument still applies in that case.

The obstruction uses the transported product arrows. If the hypotheses hold for them, the conclusion excludes the resulting character itself, even if other arrows on those vertices were contemplated. Arbitrary changes in the input multiplicity law, singular transforms without a regular realization, or projections that lose part of an individual site require further argument. The statement above does not replace those cases by continuity.
