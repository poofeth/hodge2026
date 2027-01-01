# Changing all the weights and arrows in a coupled product

There is a second obstruction, independent of the particular rank-448 law. It has a stronger rank hypothesis than [the arbitrary real coupling result](ARBITRARY.md), but permits **new multiplicities, arbitrary flat labels, a subset of the tuples, entirely new arrows and arbitrary matrix loops**. No knowledge of an input system on the individual sites is necessary. The separation part of the proof works even when all the individual ranks can drop. In particular this is a way of testing the support of a proposed coupled construction before choosing its ranks.

## Statement

Use the real symmetric chart. A site has \(n_i\) spatial coordinates, \(1\le n_i<8\), a finite set of distinct symmetric slopes \(S_i\) and the corresponding Lagrangian graphs \(G_i\subset W_i=\mathbb R^{2n_i}\). Use the real graph map and restriction of [the real trace argument](REAL.md). With \(S=\operatorname{diag}(S_i)\), write
\[
 X_S=a+b_0 S,\qquad V_S=U^t(c+d S)X_S^{-1}U,\qquad Z_S=X_S^{-1}U .
\]
Here the block change of graph coordinates is symplectic up to a common multiplier, and \(U\) has eight independent columns. A final shift, including centering, is allowed in \(V_S\). Use any finite subset of the tuples, satisfying three conditions.

1. All its first rows \(X_S\) are invertible, and for each \(i\) its block rows in \(Z_S\) have rank \(n_i\) on at least one tuple. Alternatively each occurring site list can pass the [transversality test](GROUPS.md), which the full 48 labels do, with no projection rank assumption. At a common tuple, incident steps of distinct sites have distinct spatial lines. Full joint rank of each pair suffices, but even containment of one step line in the other row space is allowed. Take the incident steps across all flat types with this tuple.
2. There is one tuple label per distinct line type. Several flat types can have the same slope, with arbitrary multiplicities.
3. All allowed nonloop arrows change one site by a rank-one spatial step. It suffices that the actual arrows do this, even if other Ext spaces exist.

For lines on the marked torus with these slopes up to a common nonzero scale, there is **no irreducible square-zero solution** with zero first character and nonzero second character on the target ray. The implication also holds for a presentation that splits into these lines on a common isogeny. In this last case one uses a simple constituent upstairs. Its translates span the whole, all slopes are preserved by deck translations, and all normalized slope masses agree with those of the full system by [descent](CUBE.md).

The proof uses two ingredients. First, the equations force the five output quadratic tests to be sums of local quadratic forms on the site graphs. This requires some care for arbitrary loop matrices. Second, the output Clifford action cannot be obtained by symplectic reduction from the smaller blocks. This second argument is in [the quotient proof](VOLUME.md).

## The equations to be tested

By [independent variation](DIRECTIONS.md), a putative solution gives solutions of the ordinary curved equation
\[
           b^2=o,\qquad o_S=F(\{C,V_S\})
                                                                    \tag{1}
\]
for five linearly independent choices of real \(C\) in the active span. We absorb a common scalar and sign into the arrows. Irreducibility can be kept. Indeed finitely many products of the original coefficient matrices and projectors span the full matrix algebra, an open rank condition that persists over the formal fraction field. Include the nonzero minor in the constructible projection argument. A nonempty complex Zariski open set of parameters contains five real independent choices. The allowed undirected edges and loops suffice by the construction there.

Use one such system and decompose \(b=l+\sum b_i\), where \(l\) denotes all loops and \(b_i\) uses the arrows changing site \(i\). All products below are taken in Ext unless they are explicitly coefficient matrix products. Then
\[
 \{b_i,b_j\}=0\ (i\ne j),\qquad \{l,b_i\}=0,\qquad
 B_i=b_i^2\ \text{is diagonal},\qquad l^2=o-\sum_i B_i .            \tag{2}
\]
For two changed sites the first assertion follows by sorting endpoints in the square. At adjacent endpoints any two nonloop steps must have the same surface direction, since two independent changes would have complex rank four. Their product is zero on the quotient surface, whose difference line has index one. Thus the loop equation is separate. Other distinct endpoints reached twice on a single site give zero by (1). Different flat lines of the same slope have zero Ext. This proves (2).

Write \(D_i(S)\) for the space of antiholomorphic forms given by the two elliptic copies of the site rows of \(Z_S\). Its abstract frame space of dimension \(2n_i\) is denoted by \(D_i^0\). Denote the map from this frame by \(p_i(S)\). From here through (5) and its proof we drop the requirement of full individual ranks. We only need distinct lines for incident steps of different sites. The map need not be injective. A step at \(i\) uses the two copies of a single covector of that site under \(p_i(S)\), by the symplectic difference identity of [the first reduction](REDUCTION.md). Its direction will mean this two-space. Every return along it is a multiple of its exterior volume. Keep each undirected pair \(e\) of local labels at \(i\) separate. Write \(b_e\) for its arrows, summed over the other labels and all flat types. Then \(B_e=b_e^2\) is diagonal and \(B_i=\sum_{e\text{ at }i} B_e\). Also \(\{l,b_e\}=0\) and \(\{b_e,b_j\}=0\) for \(j\ne i\), since the endpoints determine the transition at \(i\). Fix a local step covector \(v_e\) for each pair and put \(E_e\subset D_i^0\) equal to its two copies. At each vertex over either label we have
\[
             B_e=(\Lambda^2 p_i(S))F(v_e v_e^t)\,H_e ,
\]
with a unique multiplicity matrix \(H_e\). Assemble these as block diagonal matrices, with zero blocks elsewhere.

On an edge at \(j\ne i\) the frames \(p_i(S)\) agree modulo the step direction at \(j\). Indeed the inverse first row changes by a rank-one update with precisely this row direction. Projection modulo that direction is injective on \(p_i(S)E_e\) for any \(i\)-transition incident at either endpoint, by the condition on step lines. It may have a kernel on the full frame. This property allows comparison of the coefficients at the two vertices even though the projected spaces vary.

## Two transport facts

The following details handle all flat types at a tuple. We work at fixed vertices, meaning the original line types, not just their spatial slopes.

* Every matrix \(H_e\) at \(i\) commutes with every coefficient of \(b_j\) for \(j\ne i\). In fact \([B_e,b_j]=0\) by the separate anticommutator. Multiplying an edge label by scalar forms in its kernel variables is the tensor with those forms after passage to a splitting isogeny. This is injective on the tensor of the label space with exterior forms modulo the two-space of the step. The frame comparison just proved therefore gives the coefficient statement separately for every label.
* A nonzero product of two coefficient steps at distinct sites can be written as a linear combination in the other order, with the same endpoints. For a fixed order the intermediate tuple is unique. Its several flat types do not introduce a kernel in this assertion. Indeed the two step directions are independent, using the same frame comparison. The maps to their surface quotients give a surjection to a product of two surfaces. After dividing by its connected kernel it is an isogeny. Fix the endpoint line difference. Each intermediate line realizes that difference as the pullback of an external product of the two surface lines. Distinct intermediate lines give distinct external products, since the individual quotient maps have connected kernel. The different external products differ by nontrivial characters of the finite isogeny. Their cohomologies inject into disjoint character spaces on pullback. This follows by decomposing the pushforward of the structure sheaf into flat character lines, or by the deck action. The final connected-kernel pullback is injective by a splitting isogeny. On each product the tensor of the two edge spaces injects by Künneth. Thus **all** terms in one order together have an injective product on the direct sum of those tensor spaces. Take a linear left inverse in the first equation of (2) to obtain the assertion. An unavailable alternative means the original coefficient product vanishes.

The second fact does not assert that the two tensor product bases are the same. Only a linear rewriting is used.

## Keeping track of loops

For a functional \(u\) on all antiholomorphic forms denote the contraction of the loop by \(L(u)\). At each vertex it is a matrix. For a step from one vertex to another, (2) gives
\[
              L_{\rm target}(u) A=A L_{\rm source}(u)
                \quad\text{if \(u\) kills the step direction},       \tag{3}
\]
for every coefficient \(A\) of the step. In addition
\[
              [L(u),L(v)]=o(u,v)-\sum_k B_k(u,v).                    \tag{4}
\]
The term \(o(u,v)\) is scalar at each vertex.

At every vertex \(s\) and every site \(i\) take the unital algebra \(\mathcal B_{i,s}\) generated by all \(H_e\) at \(i\) and their iterated commutators with the **actual** loop matrices \(L(u)\) at this vertex. It is a finite-dimensional complex matrix algebra. It is preserved by commutators with the loops. The following argument explains why all its generators can be transported across a different site, despite possible rank loss.

Fix a step at \(j\ne i\) between \(s,t\), with direction \(M\). Consider pairs of generators at \(s,t\) built with the same initial \(H_e\) at \(i\), using the same sequence of functionals \(u\) annihilating \(M\). Include zero values of a generator where appropriate. The algebra generated by these pairs has the following properties.

1. Every arrow coefficient on this step intertwines the paired actions, in its given direction, by the first transport fact and (3).
2. The two projections of this algebra onto the respective local algebras \(\mathcal B_{i,s},\mathcal B_{i,t}\) are surjective.

To prove the second, at one endpoint write \(D_u=\operatorname{ad}L(u)\). We use induction on the number \(k\) of commutators, simultaneously for every step. At order zero there is nothing to lift. Whenever surjectivity holds through order \(k-1\), all the generators at \(i\) through that order commute with every order-zero generator \(H_f\) at \(j\). In fact the latter is a sum of coefficient returns through particular neighbors. For a given neighbor, express the first operator using paired generators across that edge. It can then be carried past both factors in each return. This is an equality at the given vertex and needs no consistent choice of lift to different neighbors.

Consider \(D_{u_1}\cdots D_{u_k}H_e\) modulo the vector space of the algebra generated at \(i\) through order \(k-1\). In this quotient it is symmetric in its \(k\) arguments. Interchanging adjacent derivations produces commutation by (4) on a lower-order generator. All terms except the \(i\)-returns commute with that generator by the preceding induction. Applying any remaining outer derivations by Leibniz therefore gives just products of \(i\)-generators of strictly lower order. In the innermost slot the expression uses only the restriction to the two-space \(p_i(S) E_e\), since \([l,B_e]=0\) and \(B_e\) is its exterior volume times \(H_e\). In detail, wedging with that volume kills precisely the forms on the two-space, so \(D_u H_e=0\) for an annihilating functional. If the return is absent the entire expression is zero. Otherwise this two-space is disjoint from \(M\). Symmetry now allows each slot to be extended to a functional annihilating \(M\), with an error in the preceding algebra. This proves surjectivity through order \(k\).

The algebras at any two distinct sites commute at each vertex. We have just proved this for all orders at \(i\) and order zero at \(j\). Induct on the order at \(j\) using Jacobi, since commutators with actual loop matrices preserve \(\mathcal B_{i,s}\).

## Trace values on simple constituents

We give some matrix details to deal with algebras that have a radical. At a fixed vertex let \(\mathcal B\) be the algebra generated by all the commuting site algebras. Each simple constituent of its multiplicity space is a tensor product of simple constituents at the individual sites. Indeed the radical of any site algebra generates a nilpotent ideal in \(\mathcal B\) by commutation. After quotienting by these ideals we have an image of a tensor product of products of full matrix algebras. For the elementary facts used here, take a composition series of a faithful module of a finite-dimensional complex algebra. On the distinct simple types the algebra maps onto a product of full matrix algebras by the complex matrix algebra theorem and the Chinese remainder theorem for distinct maximal two-sided kernels. The common kernel lowers the series, hence is nilpotent, and gives the radical. In particular every simple type in the quotient appears in that faithful module.

On a simple type at site \(i\), record the vector of normalized traces of all its \(H_e\) at \(i\), using every transition of the given local label. Different types may have the same vector. On each constituent of \(\mathcal B\) equation (4) gives the identity
\[
               F(\{C,V_S\})=\sum_i(\Lambda^2p_i(S))H_i,                \tag{5}
\]
where \(H_i=\sum_e h_e F(v_e v_e^t)\) and \(h_e\) is the recorded normalized trace. The trace on the left of (4) is zero on each constituent, as we now verify.

The loop matrices normalize \(\mathcal B\) under commutator. Exponentiation therefore preserves its radical \(J\) and every simple block modulo \(J\), since it varies continuously. Lift the block identities to mutually orthogonal idempotents \(e_\lambda\) in \(\mathcal B\) by choosing an element with distinct scalar residues at the blocks and taking its generalized eigenspace projectors. The eigenvalues are exactly these scalars by a composition series, and the projectors are polynomials by interpolation with multiplicities. Off-diagonal parts of each loop matrix belong to the radical, since \(e_\mu L e_\lambda=e_\mu [L,e_\lambda] e_\lambda\) when \(\mu\ne\lambda\). Hence the trace on the image of \(e_\lambda\) of the compression of \([L(u),L(v)]\) vanishes. On that image the diagonal terms are ordinary commutators, and the other terms are products in the radical with zero trace. The commutator itself is in \(\mathcal B\) by (4). A composition series now identifies this compressed trace with its trace on the indicated simple block multiplied by the number of copies. This proves (5).

## Ordering the true transitions

We work with words between specified vertices. Besides true step coefficients and loop matrices we allow operators from an individual site algebra at a vertex. Such operators do not change the vertex. Words can be rewritten as linear combinations with all true steps and site algebra operators in any prescribed site order, ignoring loops when recording the order.

Without intervening loops, interchange two out-of-order steps at distinct sites by the second transport fact, the surjectivity of the paired actions or commutation of the two algebras. If one is an algebra operator, move any intervening loops past it first. The commutator error is an algebra operator at that site with one fewer loop. If both are true steps, at the middle vertex split each intervening loop functional into ones annihilating the first direction and ones annihilating the second. This is possible by independence. Move each to its corresponding end of the interval, then pass the appropriate step by (3). Commuting loops among themselves introduces only errors with two fewer loops by (4), since individual returns are site algebra operators. Induct first on the number of loops and then on inversions in the order of sites. Throughout, the sequence of true transitions at each site is preserved in terms of its original local slope labels.

There is a nonzero word of the original coefficients between any two vertices by irreducibility. Taking any subset of the sites first gives an intermediate vertex mixing the two tuples on just that subset. Iteration proves that **every combination of occurring site labels occurs**. Also an actual transition at site \(i\), forgetting flat types, occurs with every choice of the other labels. Take a nonzero coefficient of that transition, start a word with it and continue nontrivially to a vertex having the prescribed spectators. Sort all other sites before \(i\). In a surviving term the first true transition at \(i\) is the chosen one and takes place with the prescribed spectators.

## Transport subspaces forward and quotients backward

At a vertex, the sum of all simple submodules for a site algebra with a given trace vector is preserved by the loops. Indeed exponentiating any loop preserves the simple type by the preceding automorphism argument. It is also preserved by the other site algebras by commutation. A step at any other site takes that sum into the corresponding sum at its target. To see this, an individual simple submodule is simple for the paired algebra by surjectivity. Its image under an intertwiner is zero or isomorphic as a module for that paired algebra. In the latter case it is simple for the target algebra and the \(H_e\) traces agree. The dual assertion holds for covectors moving backward, with right modules, by the same argument.

Fix a source vertex with tuple \(S\) and choose a nonzero vector in a simple joint submodule there. At a target vertex of tuple \(T\) choose a nonzero covector in a simple joint right submodule of the dual. There is a word taking the vector to a vector paired nontrivially with this covector, since its orbit span under the coefficient algebra and vertex projectors is the full representation. Reorder with a subset \(A\) of sites first. Take a surviving term and cut after those sites. At the intermediate vertex the forward vector is in the sums prescribed by the source traces at all sites outside \(A\), and the backward covector is in the sums prescribed by the target traces at all sites in \(A\).

Some joint simple constituent there has all these trace vectors at once. For each site take the sum of lifted projectors on the prescribed types of that site. The product of these commuting projectors is nonzero, since inserting it preserves the nonzero pairing. In a composition series of \(\mathcal B\) it must have a nonzero diagonal block, as a nonzero idempotent cannot be nilpotent. This gives the desired constituent and (5) for that combination of traces.

Finally take the source tuple \(S\) arbitrary. With its chosen simple submodule (5) holds for the source traces. For each site \(i\), fix once and for all a target covector for every possible value of its local label, with any target spectators. Use \(A=\{i\}\) and the target chosen for the very same local label as at the source. The intermediate tuple is still \(S\), possibly with different flat data. Only the trace vector at \(i\) has been replaced in (5). Its **projected contribution is unchanged**. Thus we can use all the fixed target vectors at once. This proves (5) with forms \(H_i(S_i)\) depending on the individual labels alone, even when the individual projection ranks drop. The choices can be made separately for each of the five independent equations and real parts taken for each real \(C\).

The [quotient proof](VOLUME.md) uses this separation with one full projection per site. The [grouping proof](GROUPS.md) supplies this property under the alternative hypothesis. Neither needs a classification of the input law.
