# A neighborhood of the coupled branches

One can choose the frames and labels in [the branch construction](BRANCHES.md) so that **every nearby square-zero system on the same input summands is reducible**. This includes simultaneous changes of the forward arrows, the internal tensor factors, the loops and all other blocks. The central system still has the prescribed 21 groups of moments. It has scalar endomorphisms and the correct strict signs at its two ends after the common inverse.

We prove a local statement for these choices. It leaves other components and special choices of the labels open. The neighborhood is on the input side of the inverse, before any splitting that could introduce new arrows.

## The choice of frames

Keep the notation \(J=\operatorname{span}(e_1,e_2)\), \(F\), \(b_F\) from [the separation argument](SEPARATION.md). Use \(\pi:\mathbb R^8\to\mathbb R^8/J\). We call \(\dim\pi(\operatorname{im}D)\) the projected rank of a spatial change \(D\). An offset index specifies one of the common ends or a branch, a stage in each of the eight coordinates, and its individual multiplicity indices. Its level is the sum of the stages numbered 0, 1, 2. The source has level 0 and offset \(A=2I\). The terminal has level 16 and offset \(B=I/2\).

Group the branch interiors according to their orthonormal frame, putting all copies and all multiplicity choices of a given frame together. Use at least two groups. The following choices are possible.

* The eight frame directions project to nonzero lines, distinct within and across frames and different from the finitely many image lines of the one-direction factors of \(F\).
* The difference of any two offsets in different interior groups has projected rank at least two.
* An interior offset differs from either end by projected rank at least two unless just one coordinate is changed. In this exceptional case the difference is a nonzero multiple of the projector on that frame direction.

Here are details that ensure the choices are compatible with the exact integer moment adjustment. Start with the finite list giving strict interior in the cone in [the branch argument](BRANCHES.md), Section "Exact integer ranks with one copy at each end." For those points first take distinct eigenvalues avoiding \(2,1/2\) and use separate generic rotations for separate points. The scalar interpolation centers additional to those points can all use **one** further common generic frame. Use copies of each selected frame throughout the 256 choices of middle multiplicities and every subsequent repetition of its branch.

The conditions are open and dense on the relevant frame choices. To see the second one, consider the list of eigenvalues of each partial offset. If both lists are nonscalar, there is a permutation matching at least two unequal pairs. For example order a pair of unequal entries from the first list against a pair of unequal entries from the second, exchanging the second pair if necessary. Both positions can then be made unequal. Thus at a relative permutation of the two frames the difference has rank at least two. A sign change can enforce determinant one. A common rotation keeps two independent directions independent modulo \(J\). If one list is scalar, its scalar is one of the interpolation centers. Those centers can be taken distinct from all levels of the nonscalar frames, so the difference is invertible. The only partial offsets in an interpolation frame that have two or more distinct stages are nonscalar. In the limit as the scalar interpolation centers tend to the two end values, there are only finitely many limiting spectra. Impose the generic condition also for every nonscalar pair of limiting spectra. For a scalar limit the actual nonscalar deviations in the interpolation frame have eigenvalues among the end values and one number strictly distinct from them. There are only finitely many stage patterns. The relevant minors as functions of the interpolation displacement are polynomials. For a fixed generic pair of frames they are not identically zero, as seen at any one sufficiently small nonzero displacement before rounding. The first and third choices follow directly from projecting a generic frame.

For precision about the rational choices, approximate the chosen frames by rational rotations with denominators coprime to 21 as in the Cayley construction of the branches. Approximate the noninterpolation eigenvalues rationally before the small common shifts for the residues. Take one common integer \(d\) clearing the projector denominators, and let the lattice denominator \(p_0\) run through sufficiently divisible multiples. The ordinary centers shift by \(j d/p_0\) for one of the 21 residues, \(0\le j\le20\). The scalar centers shift by \(21k/p_0\), \(1\le k\le17\). One can impose the nonidentity of the required minors simultaneously for these finitely many shift choices when picking the frames. Indeed fix a small positive real \(x\) representing \(1/p_0\) and independent small shifts of the noninterpolation eigenvalues. For the nonscalar limiting pairs the rank condition persists by openness. For a scalar interpolation limit equal to an end, a noninterpolation partial offset has at least one non-end value or uses the other end. In a relative eigenbasis the nonzero shift separates **every** position from the interpolation scalar for sufficiently small \(x>0\). If the interpolated partial list has that scalar limit but is nonscalar for \(x>0\), the same permutation argument gives two unequal positions. More explicitly, if the noninterpolation list differs from the common end in only one position, place one shifted position outside it. In the leading exterior square the cross term between the rank-one change and the projected shifted directions is then nonzero. The correction to the noninterpolation list is supported on that one position and cannot affect this leading coefficient. If it differs in at least two positions the limiting projected rank suffices. These leading tests are finite open conditions independent of \(d\). This proves availability after the common denominator is chosen. All later choices of \(K,H\), the common shift, and the exact positive numbers of copies are those of the branch proof. Finally choose the internal labels of [the separation argument](SEPARATION.md).

## Maps between two offsets

For two copies at offsets \(D_1,D_2\) put \(\Delta=D_2-D_1\). In the space of maps from the first to the second let
\[
       \partial_F y=b_F y-(-1)^{|y|}y b_F .
\]
The equalities here are in the Ext algebra. Tensoring by a line with spatial change \(\Delta\) is understood at the second copy. We need the following two consequences of [the coefficient proof](SEPARATION.md).

1. If \(\Delta\) has projected rank at least two, then every \(\partial_F\)-closed map of degree one is \(\partial_F h\) for a degree-zero map.
2. If \(\Delta=aP_v\) with \(a\ne0\) and \(\pi v\) a nonzero direction different from every internal projected direction, then every such map is of the form
\[
                            \partial_F h+1_F\otimes y,
\]
where \(y\) is a label for that very step.

For clarity, the grading argument there applies whenever \(\Delta\) is not supported on any \(W_i=J+\mathbb R w_i\) of the internal directions. Both cases have that property. After the inner derivation has been subtracted, any nonloop coefficient whose direction \(u\) is outside \(J\) can change only the factors in \(J+\mathbb R u\). Thus \(\Delta\) must be supported in that space. This excludes it in case 1. In case 2 we must have \(\pi u\) along \(\pi v\). There is no internal one-direction factor on this image line. The spectator change is therefore supported in \(J\). Its sum with \(aP_v\) can have rank one only if the spectator change is zero, since \(v\notin J\). So the only remaining nonloop direction outside \(J\) is \(v\) with the prescribed coefficient \(a\).

The latter coefficient commutes also with all the internal operators in \(J\). Indeed for a mixed step along \(v\) and a direction in \(J\), the plane has no other internal direction outside \(J\) and intersects \(J\) in just one line. The only two products are the two orders. Injection gives commutation. The full internal algebra is a matrix algebra, so the coefficient is scalar on \(F\). Remove \(1_F\otimes y\), which is closed by the tensor sign. In both cases any remaining nonloop in \(J\) must be the identity on spectators outside \(J\), forcing \(\Delta\) to be supported on \(J\), which it is not. Finally a loop can change at most one one-direction factor outside \(J\), by the loop argument of [the periodic proof](PERIODIC.md). The possible projected change has image either zero or an internal image line, again impossible. This proves both assertions. The separation conditions used here can be imposed for the whole finite list at once.

## A triangular pattern and its transverse equations

Order the blocks by putting the source first, the interior groups in the middle with distinct groups incomparable, and the terminal last. Call a matrix allowed if it only goes forward or stays in one block. This includes arbitrary changes within one interior group. Allowed matrices form a subalgebra. Denote the other blocks, taken together, by \(N\), and block projection to them by \(\operatorname{pr}_N\). The original arrows have form \(b=b_F+b_P\) with \(b_P\) raising level by one. They are allowed. The transverse complex is the quotient by the allowed blocks. Its differential is the projected graded commutator with \(b\).

**The first cohomology of this transverse complex vanishes.** Take a transverse cocycle \(Y\) of degree one. Eliminate its forbidden blocks in order of increasing level difference \(d=\text{target level}-\text{source level}\). Suppose smaller differences have been removed. At difference \(d\) the equation is just \(\partial_F Y_d=0\), since \(b_P\) raises level. Subtract a transverse degree-zero boundary at this difference. This may change the next difference, which has not been treated yet. By the two offset assertions, the only remaining possibilities are
\[
 \begin{array}{ll}
 \text{terminal to one interior index }v &\text{at level }14\text{ or }15,\\
 \text{one interior index }u\text{ to source} &\text{at level }1\text{ or }2.
 \end{array}
\]
Their coefficients are \(1_F\otimes y\). No maps between different interiors remain at difference \(d\).

For a remaining terminal-to-\(v\) coefficient, choose a level-15 index \(u\) of a **different** frame group. Its only forward step is the last step to the terminal. The \(u\)-to-\(v\) block is forbidden. At difference \(d+1\) its equation is
\[
       \partial_F Y_{vu}+(1_F\otimes y_{vB})(1_F\otimes b_{Bu})=0 .    \tag{2}
\]
Indeed the possible terms through predecessors of \(v\) use a forbidden map between interior groups at difference \(d\), already zero. Take the trace over \(F\). The first term vanishes by graded cyclicity, since this is a commutator on the common \(F\) with a fixed line twist. The second becomes \(\operatorname{rank}(F)y_{vB} b_{Bu}\). The two spatial directions are independent, so the product is injective on the tensor of label spaces. The last step is nonzero. Hence \(y_{vB}=0\).

For an index \(u\) mapping to the source use a level-one index \(v\) of a different group. Its only incoming step comes from the source. In (2) the product becomes \(b_{vA} y_{Au}\), and the terms using successors of \(u\) vanish by the same interior-block elimination. The identical trace proves \(y_{Au}=0\). These tests work for each individual multiplicity index even when its line agrees with another one. This finishes the induction.

## From a tangent calculation to a neighborhood

The last step uses the subalgebra property. On the forbidden degree-one blocks let
\[
     L(Y)=\operatorname{pr}_N(bY+Yb),\qquad
     M(h)=\operatorname{pr}_N(bh-hb).
\]
We just proved \(\ker L=\operatorname{im}M\). Choose a complement \(T\) to \(\operatorname{im}M\) there, and a complement to \(\ker M\) among degree-zero maps. By the analytic implicit function theorem a small change of basis using that latter complement puts the forbidden part of any nearby matrix in \(T\). Indeed the derivative of its projection to \(\operatorname{im}M\) in the basis variables is an isomorphism.

Now write the changed matrix \(b+D+Y\), with \(D\) allowed and \(Y\in T\). If its square is zero, projection onto forbidden blocks gives
\[
                      L(Y)=-\operatorname{pr}_N(DY+YD+Y^2).
\]
There is no \(D^2\) or other term using only allowed entries. In any fixed finite-dimensional norms \(L|_T\) is bounded below on the unit sphere if \(T\ne0\). The right side is bounded by a fixed constant times \((\|D\|+\|Y\|)\|Y\|\). In a sufficiently small neighborhood this forces \(Y=0\). Thus the terminal block is a nonzero proper invariant family after the basis change. This proves the neighborhood assertion and explains why a computation of a single tangent block would not have sufficed.

[Check 108](receipts/108_neighborhood.json) solves the transverse equations on a smaller example with two rational frames, four stages of total motion and a binary tensor in two coordinates. There are 64 indices and 86 transverse nonloop coefficients in the selected label model. The 85 independent equations leave exactly the degree-zero change of basis. The two loop coordinates in each elliptic group have zero kernel. Omitting the equations between different interior groups gives nullity 17. A planted terminal-to-interior entry fails six rows. The proof uses the full labels and all sixteen levels of the stated branches.
