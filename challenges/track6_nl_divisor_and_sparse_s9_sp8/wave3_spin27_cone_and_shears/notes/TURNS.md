# Which matrix arrows can occur in the same simple representation

The test here applies to the **untransformed flag graph** of [Wave 2r, Sections 1A and 1B](../../../../docs/WAVE2R_K24_86ORBIT_WITNESS_BRANCHES_BOUNDARY_AND_MUKAI_L4_CLOSURE.md). It uses all incidences, including those that could have zero arrow coefficients. No orbit invariance of the arrows or multiplicities is required. We work before taking a critical Fourier transform. A character test after that transform need not be a character test before it.

## Partition the edges by squares

Use real rational orthogonal projections \(P_U\) in the eight-dimensional spatial chart. All slopes have the form
\[
          M_U=M_*+c\, H\otimes(2P_U-I),\qquad c\ne0 ,
\]
in a common scale. The result applies to line bundles and to projectively flat stable bundles split into lines by a common isogeny. Allow all multiplicities, arbitrary flat twists, all arrow labels and matrix loops. The square may be zero, or prescribed by scalar diagonal two-forms.

Draw a single vertex for each distinct \(U\), even if there are several different flat types there. The undirected edges are the consecutive inclusions. Indeed the difference of two orthogonal projectors has rank one just when the larger subspace contains the smaller with codimension one. For necessity the difference has a sign, which implies the inclusion by testing on the kernel of the larger projector. An edge has a spatial direction \(W\cap U^\perp\) for \(U\subset W\). Its two-form space of degree-one scalar forms is the two-dimensional pullback \(L\) from the quotient surface. Two different edges meeting at a vertex have different directions, so the corresponding \(L\)'s are disjoint.

Give each edge its own color to start. In every simple four-cycle identify all four colors. Take the transitive closure. We call each resulting class a component of edges. **Every irreducible system uses at most one such component.** In particular if it uses more than one vertex, some one component must contain its entire support. Here a nonzero arrow uses an edge, in either orientation. Graph connectivity by itself is much weaker.

## Coefficient identities

First work with lines. For two successive steps between three distinct subspaces write \(A:u\to v,\ B:v\to w\) for individual coefficient matrices in arbitrary Ext bases. Suppose the edges have different final colors. Then there is no other middle subspace between the endpoints, since a second would give a four-cycle. We claim
\[
                                BA=0.                                  \tag{1}
\]
The two directions are independent. Both difference lines with nonzero arrows descend to their connected quotient surfaces \(S_1,S_2\), including their flat parts. This follows by restriction to the connected kernel and the vanishing of cohomology for a nontrivial flat line there. The combined quotient map \(f:B\to S_1\times S_2\) from the original abelian variety is surjective. A product of arrow labels is the pullback of the external product of the two degree-one classes. The tensor map is injective by Kunneth and pullback along an isogeny splitting the quotient up to an additional factor.

For (1) we need this injection **simultaneously for all intermediate flat types at \(v\)**. Fix the endpoint lines and one pair of difference lines on the two surfaces. Any other pair giving those endpoints changes them by a flat pair \(\chi\in\ker f^*\) on \(S_1\times S_2\). Different intermediate lines give different pairs. Factor \(f\) through the connected quotient followed by an isogeny. For the isogeny the direct image of the trivial line splits as the sum of the kernel characters, each occurring once. This is the character decomposition of the finite abelian deck group. The projection formula identifies the different product spaces with different direct summands of the cohomology after pullback. The remaining connected quotient has injective pullback here by splitting up to isogeny. Possible choices of the trivialization of \(f^*\chi\) differ only by a scalar. Thus the product spaces are independent. The off-diagonal square equation forces (1) label by label. The same argument in the other orientation gives the reverse constraints.

Let \(Z_v(\xi)\) denote evaluation of a loop on a linear functional on the scalar antiholomorphic forms. For an edge \(A:u\to v\) of direction \(L\),
\[
             Z_v(\xi) A=A Z_u(\xi)\quad\hbox{if }\xi|_L=0.           \tag{2}
\]
There are no triangles. Distinct flat types at a single subspace have zero Ext. Thus the square on this edge contains only the two endpoint loop terms. Multiplication by the scalar forms transverse to \(L\) is injective on their tensor with the label space by the quotient calculation, giving (2) with the odd sign. Finally the diagonal square expresses
\[
          [Z_v(\xi),Z_v(\zeta)]
\]
as a linear combination of the identity and products of two opposite edge coefficients through neighbors of \(v\). This is just evaluation of the diagonal exterior two-form on \(\xi,\zeta\).

## The loop argument

For different colors as in (1), we prove that
\[
                      B\,Z_v(\xi_1)\cdots Z_v(\xi_s)\,A=0             \tag{3}
\]
for every \(s\). Use induction starting at (1). Since the two direction spaces are disjoint, any functional is a sum of one killing the first space and one killing the second. Expand the word. Order the loops so the ones killing the first direction are next to \(A\) and the others next to \(B\). With this order (2) moves every loop past an outer arrow and (1) applies.

Every adjacent exchange in the ordering introduces commutator terms. An identity term shortens the word. A return through an edge of color \(c\) places an extra incoming and outgoing arrow at \(v\). At least one of the two new turns has different colors, since the two original colors were different. Its string of intervening loops has length strictly below \(s\), so induction kills that term as well. This proves (3).

It follows that any nonzero word of arrows and loops has only one edge color. If two nonzero arrows \(A,B\) of different colors occurred in an irreducible representation, the family generated from a nonzero vector in the image of \(A\) would be the whole representation. Some word \(T\) would then have \(BTA\ne0\), a contradiction.

For bundles split by a common isogeny, first refine the isogeny to a multiplication cover if needed. Pull back the arrows and decompose into line types there. Any zero product conclusion at the coefficient level needed for the original representation follows as follows. The family generated by the images of **all** arrows of one color on the cover is nonzero when some such original arrow was nonzero, by injectivity of pullback. It is canonical, preserved by the deck group and killed by all other colors by (3). It defines a subbundle that is a direct sum of isotypic subspaces, with a deck-invariant orthogonal projector for an invariant parallel metric. Equivalently it is a deck-invariant subobject in the semisimple category of the split summands, where projectors can be averaged onto the fixed image. Its descent is a sum of stable multiplicity subspaces downstairs, since Hom between distinct stable types of equal slope is zero and their endomorphisms are scalar. The descended family is invariant for every coefficient, since pullback on Ext is injective by the trace. If another color occurs, the family is proper since a nonzero arrow kills it. This proves the assertion for the original system.

The argument uses the space of labels, not just one product evaluated at one torsion point. It strengthens the individual unique-path test by controlling arbitrary intervening words. At one vertex two edges of the same final color can still have zero direct product.

## The actual 86 orbits

[Check 103](verify_103_turns.py) uses the integer inputs of [the Wave 2r verifier](../../../track2_nonsplit_eightfold_complex/verify_wave2r_k24_86orbit_and_mukai_l4_bounds.py). It includes its twelve generators of subspaces, the realized 51 subsets, the coordinate subspaces, four groups of 45-degree flags and the four additional gluing orbits. The first twelve vectors are data here, so no pseudorandom sequence is needed. Conjugation by the projected group permutes the 36 real symmetric Pauli words up to sign. We check this directly on the generators and generate all 4,608 distinct actions. We include both signs of each reflection.

Write \(S=2P_U-I\). Its coordinates are \(\operatorname{tr}(S W_i)/8\) in that basis. For consecutive dimensions the exact test is \(\operatorname{tr}(S T)=6\), or dot product \(3/4\) in the coordinates. This is equivalent to containment because \(\operatorname{tr}(P_U P_V)\le\min(\dim U,\dim V)\) with equality just for nested subspaces. The program uses integer arithmetic. It places several integer dot products side by side in separate 36-bit fields, checking the bound against carry and rechecking every match individually. Both this pass and an initial pass with separate dot products gave the same partition.

The [receipt](receipts/103_turns.json) has 668,036 vertices and 962,304 edges. Among unordered pairs of distinct endpoints there are 1,235,328 with one route of length two, 533,760 with two routes and 39,168 with four. For each pair with at least two routes we identify all the edges of all those routes. In the resulting partition 294,912 vertices belong to multiple components.

| Vertices per component | Edges per component | Components |
| ---: | ---: | ---: |
| 2 | 1 | 219,648 |
| 4 | 4 | 46,080 |
| 6 | 7 | 18,432 |
| 8 | 11 | 36,864 |
| 6,020 | 23,808 | 1 |

There are **321,025** components. The largest contains exactly the twelve coordinate orbits and DG_0123. None of the extra 45-degree fans belongs to it. The positive control is a full three-cube with one component. Removing two opposite vertices leaves a connected six-cycle with six different edge colors.

Thus arbitrary matrices satisfying the external zero products cannot make the full 86-orbit graph irreducible. Even selecting a different support on this graph has a second constraint at the critical inverse. The [pole calculation](POLES.md) tests every possible surviving component.
