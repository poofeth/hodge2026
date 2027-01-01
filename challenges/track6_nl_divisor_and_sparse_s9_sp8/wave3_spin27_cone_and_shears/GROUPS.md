# Full four-coordinate lists need no rank assumption

Use the hypotheses of [the site argument](SITES.md) on nonloop transitions and their distinct directions. Instead of assuming any individual projection rank, suppose that the local graphs at each site meet the following condition.

> For each fixed real \(n_i\)-space \(D\) in \(W_i\), some occurring graph at this site is transverse to \(D\).

The same condition for other dimensions with minimum intersection follows by extending or reducing \(D\). The condition on an \(n_i\)-space only depends on the linear span of the Plucker vectors of the graphs, since it is nonvanishing of a linear functional there. It holds for any two distinct binary labels. It holds for the full 48 labels of a four-coordinate site. Indeed the span of the wedges is the range of their positive outer-square sum. The rotations in [the denominator proof](DENOMINATORS.md) preserve that sum, so the span contains every rotated wedge of a selected plane. Some rotation of that plane is transverse to any fixed four-space by [the section proof](SECTIONS.md). This argument uses the positive input weights only to prove a fact about a span. The proposed new multiplicities can be completely different.

For these lists we prove that no solution under the indicated transition hypotheses can attain the target, even after arbitrary loss of projection rank, provided the used output slopes are in regular charts. In particular, if a proposed system uses each of the 48 local labels at every site and only changes one site at a time, it would have to use coincident spatial directions of distinct sites at some tuple. This applies even if the original collection of tuples had holes. The [ordered word argument](SITES.md) forces all tuples to be present if there are no such coincidences.

## How large a projection is accessible

Use \(N=K^\omega,\ W_0=N/K\) and \(W_A=\bigoplus_{i\in A}W_i,\ n_A=\sum_{i\in A} n_i\). By the separation proof the tuples form the full product. For a set \(A\) write
\[
 d(A)=n_A-\dim K_A,\quad K_A=K\cap W_A,\qquad
 r(A)=\max_G\dim\operatorname{pr}_A(Z_G).
\]
Then
\[
                         r(A)=\min_{B\supseteq A} d(B).                 \tag{1}
\]
The upper bound is immediate since \(\operatorname{pr}_B Z_G\) is cut on \(G_B\) by at least the independent equations of \(K_B\). For the reverse bound, use [the projection formula](CUTS.md). We want to minimize the dimension of \(K\cap(W_A\oplus G_{A^c})\) by varying spectator graphs. Allow independent generic real Lagrangians first. For disjoint \(A,D\) let \(h(A,D)=\dim K\cap(W_A\oplus G_D)\), with zero in unlisted coordinates. At a spectator \(j\in D\), projection of \(K\cap(W_{A+j}\oplus G_{D-j})\) to \(W_j\) has kernel of dimension \(h(A,D-j)\). The graph at \(j\) can have minimum intersection with this image by hypothesis. It follows for generic choices that
\[
 h(A,D)=\max\{h(A,D-j),\, h(A+j,D-j)-n_j\}.
\]
All finitely many generic ranks can be taken at once, since each one is detected by minors on ordinary graph charts. Iteration gives \(\max_{T\subseteq D}(\dim K_{A\cup T}-n_T)\). Once a minimizing tuple has been found, replace its spectator graphs **one at a time** by graphs on the actual lists. At each replacement choose minimum intersection for the one current projected subspace. It cannot increase \(h(A,A^c)\). This proves (1). It avoids inferring simultaneous generic positions for finitely many subspaces from the one-subspace hypothesis.

## Make disjoint groups with small quotients

For every index \(i\) choose an inclusion-minimal set \(A_i\ni i\) attaining the minimum \(r(\{i\})\) in (1). Two inequalities hold for all subsets,
\[
\begin{split}
 d(A)+d(B)&\ge d(A\cap B)+d(A\cup B),\\
 d(A)+d(B)&\ge d(A\setminus B)+d(B\setminus A).                       \tag{2}
\end{split}
\]
The first follows from \(K_A+K_B\subset K_{A\cup B}\). For the second, project \(K_A,K_B\) to the shared coordinates \(W_{A\cap B}\). Their images are symplectically orthogonal by isotropy. The dimensions of these images sum to at most \(2 n_{A\cap B}\), and their kernels have dimensions \(\dim K_{A\setminus B},\dim K_{B\setminus A}\). This is the second inequality.

The sets \(A_i\) are nested or disjoint. If \(i\in A_j\), the first inequality forces \(A_i\cap A_j\) to attain the minimum for \(i\), hence \(A_i\subseteq A_j\). The same argument applies with the roles reversed. If neither distinguished index belongs to the other set, any overlap would contradict the second inequality, since deleting that overlap would strictly raise both values by minimality. In particular the distinct maximal sets form a partition. For each maximal group \(A=A_i\),
\[
                       r(A)=d(A)\le n_i<8 .                           \tag{3}
\]
This is why combining sites does not introduce an uncontrolled large block.

## Apply the quotient in stages

Inside \(W_A\) reduce by \(K_A\), obtaining a symplectic space of dimension \(2d(A)\). Each tuple of labels in \(A\) gives a Lagrangian in this space, the image of \(G_A\cap K_A^\omega\) using the orthogonal inside \(W_A\). The projection on this intersection is injective since \(K_A\cap G_A=0\) by regularity. Thus the sum of the local \(H_i\)'s of equation (5) of the site proof restricts and descends to a quadratic form on this new graph. It depends only on the group label.

The remaining reduction by the image of \(K\) is regular and gives the original output, with the same first coordinates. Indeed, the quotient by \(\bigoplus_A K_A\) identifies each original \(Z_G\) isomorphically with the new intersection. This follows by lifting the group graphs along the above injective projections and imposing the remaining pairings with \(K\). Every group now has some full projection by (3). A transition changing one original site changes just one group. The two group graphs meet in codimension at most one because their original graphs did, and the codimension is exactly one since the step survives in the final output. Each such transition occurs with every choice of other labels. A zero-dimensional group cannot have such a transition.

The group graphs span the new group space. To see this, the original local graphs span their spaces by the transversality condition. Inside the group, apply the spanning observation of [the quotient proof](VOLUME.md) with null space \(K_A\) and all sites free. That argument only uses regularity, spanning by the graph lists and surviving steps on the full product. It proves that the intersections span \(K_A^\omega\) inside the group, as required. Thus there are no common directions to remove after grouping. Even if two nonadjacent group labels give the same Lagrangian we can use them as separate labels throughout the extension proof. Every transition used in its spanning and propagation argument changes the Lagrangian.

Now apply the extension and Hamiltonian volume argument of [the quotient proof](VOLUME.md) to these groups. Equation (2) there would require one group of dimension at least 16, contradicting (3).

The [finite checks](verify_74_groups.py) illustrate the two inequalities, the need for the symplectic one, and the varying-rank calculation. The grouping proof is independent of the number of sites and of the number of ranks tested.

## Scope

This result concerns entirely new arrows, including arbitrary matrix loops, assigned on actual regular tuples. It does not cover extra arrows that change several sites, or a vertex at which two sites use the very same direction. A partial list must meet one of the rank or transversality conditions, and is not silently completed with missing labels. The original product **character** with its determinant weights, including singular corners, is excluded for all projections by [the separate positive-trace proof](ARBITRARY.md).

## A rank loss with every step surviving

Take three four-coordinate sites, with the null space generated by simultaneous horizontal translations. Thus the equation of \(N\) is \(y_1+y_2+y_3=0\). Let the three new graph slopes be
\[
         R S_1 R^t+3I,\qquad S_2+\operatorname{diag}(-1,2,2,2),
                    \qquad S_3+\operatorname{diag}(-1,2,2,2)
\]
for the 48 original reflections, where \(R=I-2hh^t/39\), \(h=(1,2,3,5)^t\). The first displayed matrix is always invertible. Each of the last two has kernel zero except for five labels where it is the first coordinate axis. This proves regularity before choosing a common output chart. All subspaces are rational, so a common transverse output chart may be chosen rational as well. The first projection has rank three at \(48\cdot5^2=1,200\) of the 110,592 tuples. Elsewhere it has rank four. The other two projections always have rank four.

A linear relation on the three first-coordinate spaces when restricted to \(Z_G\) must be given by multiplying the three displayed matrices by the same vector. For a disappearing step or coincidence between two sites, at least one of the three products must vanish. Thus the first site participates and its step would be proportional to the first column of its displayed matrix. [The receipt](receipts/74_groups.json) excludes that on all 288 directed first-site transitions. Removing the rotation gives four failures. A second test finds 207 independent symmetric evaluations on the 20-dimensional space \(N\), using just 41 tuples. The upper bound is \(210-3\) from the three pulled equations \(x_i^t x_i=|y_i-D_i x_i|^2\) with the indicated shifts \(D_i\). These are independent, for example on \(y=0\) using just one \(x_i\) at a time.

For the partition test use four sites of size four. Kill three horizontal coordinates of site 1, and link its remaining symplectic pair to one pair of site 2 by an antisymplectic graph. Kill one horizontal coordinate on site 3 and two on site 4. The minimal sets at 1 and 2 are nested, giving maximal groups of sizes \(3,3,2\) after reduction. Reusing the same first pair in a second link to site 3 violates isotropy and gives overlapping, non-nested minimal sets. This control still passes the first inequality in (2) on all subsets but fails the second on six ordered pairs.
