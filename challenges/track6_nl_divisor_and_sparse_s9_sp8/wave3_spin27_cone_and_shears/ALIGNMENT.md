# Aligning the actual lines of all 21 columns

The [adjoint construction](ADJOINT.md) admits a choice with the following stronger properties. Keep the curved square, scalar endomorphisms, positive full character and the strict fourth ratio. Before the final inverse, use **one line type per slope** across all columns. Use the actual nonzero arrow graph of this system for the [compatible assignment test](LINEAR.md). Then in either elliptic group its entire space is
\[
                     f_s=a+S_s v,\qquad a,v\in\mathbb C^8 .          \tag{1}
\]
It has dimension 16. This also holds after the common inverse in the new coordinates. In particular, no further scalar assignment can attach an extra translation to one site only. The construction gives actual coincidences where both sites can change by high ranks in a single step of the total slope. Matrix-valued forms can still distinguish the multiplicity spaces. The invariant odd part remains.

## A local calculation on all 2,304 corners

Use the smaller regular input of [the integral calculation](INTEGRAL.md). In its untransformed coordinates the slopes are \(R=\operatorname{diag}(S,T)\), with \(S,T\) reflections on the two four-spaces. Every label lies on a full path of successive inclusions from \(-I\) to \(I\). These are actual edges by the nonzero pencil at \((1,1,1,1)\). Along such a path the increments of the slope have mutually orthogonal images. On an intermediate space with projector \(\Pi\), compatibility forces
\[
                     f=f_-+\Pi(f_+-f_-).
\]
This is (1) for \(R=2\Pi-I\). All these assignments work, including on paths not chosen in the argument.

Here is the explicit transport. Let
\[
 Z_i=\operatorname{diag}(W-FS_i,I),\quad
 X_i=\begin{pmatrix}F+WS_i&K\\ K^t(W-FS_i)&T_i\end{pmatrix},\quad
 V_i=P-2Z_iX_i^{-1},
\]
where \(W=IJ\,(XI+ZI+JJ), F=JJ-XI, K=JX\) in Pauli notation. We use the site order of [verifier 83](verify_83_alignment.py), with \(P\) off diagonal. Since \(V_i\) is symmetric,
\[
 X_i^t(V_j-V_i)X_j
   =2(Z_i^t X_j-X_i^t Z_j)
   =2\operatorname{diag}(5I_4,I_4)(R_j-R_i).
\]
All first rows are invertible. On an edge the image on the right is the original line, and \(X_j-X_i\) is a fixed left multiple of \(R_j-R_i\). Hence \(X_i^t f_i\) gives an isomorphism of the two assignment spaces. The new slopes span the full 36-dimensional affine space. Thus their constants and translations in (1) are independent and exhaust the space. The [integer check](receipts/83_alignment.json) uses all 13,824 ascending edges. The assignment dimension here is for **one** elliptic group.

The same fact holds for \(G(D)=\operatorname{End}_0 D\) of this input. Lift an assignment to the labels \(V_i-V_j\), letting \(i,j\) vary separately. Every edge in either copy survives on these labels. For a step matrix \(B:D_i\to D_k\) use a matrix unit in \(\operatorname{Hom}(D_j,D_i)\) whose product with \(B\) is nonzero. For \(j=i\) one can instead use a traceless diagonal acting by different scalars at \(i,k\). For \(j=k\) the commutator has nonzero blocks on the two different diagonals. The other cases and the dual step follow from the same multiplication. Here the letters denote whole multiplicity spaces of a line. Work on the actual slope graph, ignoring repetitions of an edge.

Fix \(j\). The assignment has the form \(a_j+V_i v_j\). Along any step of \(j\), its change must lie in a fixed line for **every** \(i\). For \(y\ne0\) the vectors \(B y\), \(B\) symmetric, span the whole eight-space, so the full difference span forces \(v_j\) constant. The values at \(i=j\) then force \(a_j=a-V_j v\). The argument is unchanged under a rational color rotation, a common scalar rescaling or sign.

## Using the same line representatives

Choose the split systems of the adjoint construction with torsion flat choices. The initial supports pass through zero and all polar twists can be symmetric. In the transforms, preimages of supports under isogenies are translates by torsion points. On a splitting cover the addition formula gives inverse lines, pullbacks of symmetric lines up to torsion, as in [the kernel calculation](KERNEL.md). All further translations of inputs, if needed in a finite open condition, may be taken torsion by density. Distinct slopes on a single low or high system remain distinct. After common multiplication all equal slopes even across systems give identical lines. Indeed two symmetric representatives differ by two-torsion. A further scalar cover is injective on arrow classes and leaves a representation on already split, distinct slope types irreducible. We use rigidifications for the line products as in [the Lie calculation](LIE.md).

We replace the independent translations used to distinguish whole factors by **loops**. In each underlying low or high system \(D\) add to its arrows the normalized Atiyah evaluation in a chosen translation direction \(v\). The square is unchanged by odd centrality. On \(G(D)\) the resulting addition is the induced evaluation. For each new factor in each branch choose its own \(v_i\), reusing it on all descendants. On products these additions at a tuple of adjoint slopes \(S_i\) give one scalar one-form with vector
\[
                                \sum_i S_i v_i
\]
in the first elliptic group, extending a tuple by zeros. Choose the \(v_i\) to make these vectors different whenever the tuples of slope matrices differ. There are just finitely many proper linear conditions. For the same reason we can take one scalar component of the loop so that, for each fixed nonzero change \(\Delta\) of slope, the values of that component on \(\Delta v_i\) are pairwise distinct among factors using that change.

Add the same arrows between prefixes and the same root rows as in the adjoint construction. They go from even lengths to odd lengths. They commute in the graded sense with the added loops since the changed factor has slope zero on the joining entries. Thus all mixed products still cancel. The coefficient of any scalar loop is a sum of its diagonal part and a commuting nilpotent part from those entries. The two are recovered separately by Jordan decomposition. For nonloop entries with fixed line ratio, the commutator with the chosen diagonal part separates the factors by their distinct eigenvalues. Polynomial interpolation in the commutator recovers each factor's aggregated coefficient, acting with identities on the spectators and by zero where the factor is absent. This works on the full list and on each node. Aggregation is permitted since the line identifications for a fixed ratio use the same rigidified tensor product.

It follows that the nonloop arrows together with the diagonal loop parts are irreducible on each nonempty node and inequivalent between distinct nodes. Indeed on a node they recover all the individual coefficient Lie algebras of [the adjoint proof](ADJOINT.md). Distinct nodes use different sets of factors, even when all the lines of two nodes agree. Intertwiners therefore have the same scalar conclusion using the root rows. This also works for an intertwiner to a common translate. Pullback by that translation preserves the diagonal loop values, and on the translated system the same eigenvalue separation and irreducibility hold. A translated nonzero-ratio coefficient has the same slope change, with an invertible linear change of its label space. No node can be isomorphic to a translated node with a different set of active factors since its set of nonzero eigenvalues of the commutator at each fixed change identifies those factors. Consequently the argument with twisted intertwiners in the adjoint proof applies after the common inverse too. At a line that splits on the output cover each original nonzero step survives on a primitive constituent, since its deck translates span.

## Adding enough common slopes

One can insert an arbitrarily small amount of second character while forcing agreement of the vectors \(v\) in (1) on the whole list. We now use \(v\) for assignment coefficients independently of the chosen loops. Start with the finite products and their two versions with extra color triples, before the positive ranks and masses of prefixes are fixed. Insert at the **beginning** of every list \(m\) low adjoints with the same small scale \(1/n^2\), applying the list's color rotation to them as well. The first factor is still low. As before, choose the independent loop values on the individual copies after fixing the finite list.

For any fixed choice of the remaining slopes the assignment on these \(m\) factors is a constant plus their total slope times one vector. In fact it is affine separately in each, by the adjoint result. Along every edge of the other factors the direction of that edge is independent of the chosen adjoint's slope. Its translation coefficient is constant by the same full-span argument. Exchanging identical factors preserves the total line, so all their coefficients agree. Connectivity of each remaining graph follows from irreducibility before adding loops. Thus on each full list the dependence on the first \(m\) factors is
\[
                          a(y)+T v,\qquad
                 T=n^{-2}\sum_{j=1}^m S_j ,
\]
where \(y\) specifies all remaining labels. Each label of any prefix is a label of a full list on the same slopes, by extending by zero. Every step of the extended product on one factor gives a nonzero edge on the collapsed graph, by the independent recovery of the individual coefficients.

The rational differences \(V_i-V_j\) span all symmetric matrices in each color. Write every required remaining total slope \(Y(y)\) as a rational combination of these differences in that color. Also do so for \(I\) in every color. Take \(n\) sufficiently divisible to clear all denominators with \(n^2\). With \(m=O(n^2)\) sufficiently large, realize every one of these sums in the first \(m\) factors alone, reversing pairs for negative signs and padding by zero. Compare the representations \((T=0,y)\) and \((T=Y(y),0)\). The common slope forces \(a(y)=a(0)+Y(y)v\). Finally the common labels \(0,I\) force the same \(a(0),v\) across all branches and colors. This proves (1).

The inserted centered products approach character one since \(m/n^4\to0\), by expanding the logarithm in bounded degree. Choose the prefix weights sufficiently small after this choice. All open signs and the rank-20 solve of [the common inverse](COMMON.md) persist, and so does the strict ratio. A final common slope scaling near one just multiplies the two comparison slopes by the same scale. The rational color solve is exact. Transport of (1) through inversion follows from the first-row rule of [the linear test](LINEAR.md), or directly by multiplying the assignments by \(S+Q\). This sends constants and translations on the output to all constants and translations on the input.

## One simultaneous square and what it changes

Write \(V_i\) for the 2,304 regular matrices in site order, numbered from zero. The [exact coincidence](receipts/83_alignment.json) is
\[
       V_{681}+V_{1676}= V_{749}+V_{1217}.
\]
Use that common source and the other three corners
\[
         (461,1217),\quad (749,1203),\quad (461,1203).
\]
Starting with the **first** description of the source, the two individual spatial changes on the first step have ranks four and three, or three and four. In both cases their sum has spatial rank one. In the second description the two steps are changes of single labels. The two rays have primitive vectors
\[
        (1,3,2,0,-2,0,3,1),\qquad (1,11,-5,21,7,5,3,13).
\]
Their exterior product has squared norm 22,496, giving a spatial-rank-two difference at the opposite corner. These four slopes occur in the first two inserted adjoints by holding their subtracted indices fixed and different from the displayed indices. The two paths can be used with the same two surface arrows in opposite orders. Both products are nonzero by the product isogeny argument of [the bridge calculation](BRIDGE.md), and they cancel. At the level of individual multiplicity vectors this square alone can be obtained by matching the first two source descriptions by a change of basis on the shared line. It does not imply that freely redirecting only some of the original arrows preserves their square.

The sum \(V_i^2+V_j^2\) changes by a rank-four matrix at the two descriptions of this one line, with first entry \(10/3\). For the adjoint version subtract a common fixed \(V_k\) from each of the two slots, which leaves that difference unchanged. Hence these labels cannot support a scalar assignment for that separate quadratic expression. The chosen loop component, however, resolves the multiplicity vectors. The individual site evaluations remain closed **as matrices** since they commute with the additional loops. The trace pairing at the end of [the adjoint calculation](ADJOINT.md) still detects the missing obstruction. This explains precisely why aligning the slope graph and collapsing its scalar assignments do not yet produce an irreducible answer.
