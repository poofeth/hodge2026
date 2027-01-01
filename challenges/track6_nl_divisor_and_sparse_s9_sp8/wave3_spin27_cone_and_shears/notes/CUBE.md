# A full-rank quiver beyond the four-cycle

The construction has 256 vertices. Every centered vertex slope has complex rank 16 and all 1,024 edges change the slope by complex rank two. Before taking the large averaging tensor the rank is 10,450,944. Its normalized second character has traces
\[
             \frac{108}{7}(41,-75,333,29)
\]
in the second marking. The squared projection fraction after averaging is \(83167/87104\), about 95.48 percent. It has a strictly positive value of the trace bound.

## Start with two graphs on a surface

Write \(E=\mathbb C/(\mathbb Z+i\mathbb Z)\). In \(E_x\times E_y\) take the structure sheaves of \(y=0\) and \(y=2x\) with multiplicity spaces \(\mathbb C^3,\mathbb C\). The graphs intersect transversely at the four points indexed by \(E[2]\). In either direction there is a degree-one generator at each intersection and no other Ext between the distinct graphs. This follows by the one-equation resolution restricted to the other graph. The restriction is regular with reduced zero set of length four. Serre duality pairs opposite labels at the same point. Products at different points vanish since the two classes come from local groups on disjoint supports. Equivalently the sheaf duality pairing is diagonal on the four summands.

Use the row \((1,1,1)\) at \(x=0\) in the forward direction and the column \((1,1,1)^t\) at \(x=1/2\) in reverse. At the first vertex use a loop from a nonzero scalar \(H^1(\mathcal O_E)\) class on the graph, times \(\operatorname{diag}(1,2,3)\). It is the restriction of a scalar class from the surface. Its square vanishes, and the mixed products with the two arrows vanish in the zero cross Ext of degree two. Thus the whole square vanishes. The row and its two loop powers span the dual three-space by a Vandermonde determinant. The column and its powers span the three-space. With vertex projectors this generates all matrix units, proving irreducibility.

Take eight **external** factors and sum the eight odd operators. The crossed anticommutators vanish by the graded tensor sign. The corner indexed by \(I\subset\{1,\dots,8\}\) is the structure sheaf of the graph
\[
            y=2D_I x,\qquad D_I=\operatorname{diag}(1_{i\in I}),
            \qquad m_I=3^{8-|I|}.
\]
The Künneth decomposition separates the eight operator components, including the loops. Summing over the unchanged bits recovers every matrix unit on each factor. Thus the product still has zero square and is irreducible.

## Shear, transform and center

Use the five real words of [the second marking](DIRECTIONS.md). Put
\[
 G=C_3+C_4+C_5,\quad G^2=3I_8,\quad B=I_8+G,\quad K=I_8+2B .
\]
First apply the common integral automorphism \(x'=x+By,\ y'=y\). On the graph the projection to \(x'\) is \(\pi_I=I_8+2BD_I\), with determinant \(d_I=\det K_{II}\). All these determinants are odd. Use determinant one for the empty minor.

Next apply the relative Poincare transform in \(y'\). This is the identity on the \(x'\) factor times the elliptic-product equivalence of [Mukai, Theorem 2.2](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/BDBEBAC584BE15236C2D62C383A34245/S002776300001922Xa.pdf/duality-between-dx-and-with-its-application-to-picard-sheaves.pdf). Its inverse follows by taking the same product with the inverse kernel. In particular all products and arrow coefficient tests are preserved.

On one graph the transformed bundle is the pushforward along \(\pi_I\times 1\) of the normalized Poincare line evaluated at \(2D_Ix\) and the dual variable. The projection is finite etale of degree \(d_I^2\), so there is no higher direct image. Pull back by that projection. The result is a sum over deck translates of the line with common translation-invariant curvature. The induced connection on the pushforward is projectively flat. The rank and normalized slope matrix are therefore
\[
     r_I=d_I^2,\qquad X\otimes S_I,\qquad
     S_I=2D_I\pi_I^{-1}=2\,\operatorname{pad}\big((K_{II})^{-1}\big).
\]
The padding inserts zero rows and columns outside \(I\). Indeed the Poincare mixed matrix on the cover has block \(2D_I\), and the inverse pullback gives the formula since \(D_I\pi_I^{-1}\) is symmetric. We choose the Poincare sign accordingly. Stable factors are simple by equivalence, and the scalar-curvature connection makes each polystable, hence stable. Their slopes are distinct and hyperholomorphic for \(J\otimes I_8\). The empty corner is a line.

Pull back by the isogeny whose transpose is \(R\otimes P\), and twist by the same integral line on all corners, where
\[
 R=\begin{pmatrix}1&1\\-1&1\end{pmatrix},\quad
 P=3(I_8+G),\qquad \mu=9I_8+6G .
\]
Since \(R X R^t=2H\), with \(H=\operatorname{diag}(1,-1)\), the desired twist has matrix \(-2H\otimes\mu\). The final slopes are
\[
       M_I=2H\otimes(P S_I P^t-\mu).
\]
They satisfy \(M_I\epsilon'=-\epsilon'\bar M_I\), so they are hyperholomorphic and have slope zero. There is no assertion that every stable factor stays simple on this cover. Regroup into stable types after pullback.

For the exact computations let \(J_I\) be the padded adjugate and \(N_I=2P J_I P^t-d_I\mu\) in this paragraph only. Direct integer calculation gives
\[
 \sum m_I d_I^2=10450944,\qquad \sum m_I d_I N_I=0 .
\]
Thus the first character vanishes. Each \(N_I\) has rank eight. On neighboring corners \(I,J\), the difference \(d_JN_I-d_IN_J\) has rank one. This is also the rank-one update of a principal inverse by bordering. [The cube certificate](../receipts/02_cube.json) checks the determinants, adjugates, all neighboring differences, distinctness, and the full exterior trace. It builds the 64 by 64 covariance \(\sum m_I\operatorname{vec}(N_I)\operatorname{vec}(N_I)^t\). Each denominator in the two slope factors cancels against the rank \(d_I^2\). This covariance has rank 36. The trace computation uses all 120 exterior axes and the negative second minors.

## Why pullback and averaging preserve irreducibility

For completeness use the descent argument of [Wave 2 stability, Section 4](../../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md). Pullback by a finite isogeny keeps the scalar-curvature bundles polystable. Every nonzero minimal invariant system in the pulled back multiplicity spaces generates the whole by deck translates. Indeed their sum is invariant, is a direct summand with an equivariant splitting by averaging, and descends. The cross Ext class vanishes downstairs because pullback on Ext is injective by trace. Original irreducibility forces the sum to be the whole. A sum of simple subrepresentations is semisimple. Thus a failure of irreducibility upstairs would give a nonscalar endomorphism intertwining the arrows.

The invariant endomorphisms are scalars downstairs. A nontrivial deck character would therefore give an intertwiner downstairs to a twist by a nontrivial flat torsion line, by projection formula. Its kernel and image are invariant, so it must be an isomorphism. Distinct slopes force it to preserve each slope type. This is impossible for the empty corner line. The argument works for every composite isogeny, and a common line twist does not change it.

The [chart and orbit certificate](../receipts/03_orbit.json) gives a Gaussian integral matrix \(T\) satisfying \(T T^\dagger=8I,\ T\epsilon'=\epsilon\bar T,\ g_jT=Tg'_j\). Pullback by the transpose sends the second marking to the original one and scales the traces by 64. To average, use the 256 products of the first six spatial Clifford signs and two color signs. They distinguish all 120 skew axes. Then permute the seven letters by the 2,520 even permutations and cycle the three colors. The lifts of transpositions use \((I+g_i g_j)/\sqrt2\). The even permutations need at most six transpositions and an even number of them. The color cycle uses the unit \((I+j_1+j_2+j_3)/2\) for the three quaternionic color units or its inverse. Thus multiplying each entire lift by 16 clears all denominators. Each lifted map scales second characters by \(16^4\). The average is scalar on the four blocks.

Here are details realizing the average by a single system even with loops. After a common multiplication cover every transformed corner is a sum of **identical** lines. For example \(N=\operatorname{lcm}_I(|d_I|)^2=496175625\) suffices. One multiplication by the least common multiple factors through each \(\pi_I\) by the adjugate. The translated Poincare lines differ by torsion dividing the same least common multiple, which a second such multiplication kills. All isogenies can be composed with this scalar one. The corner systems remain irreducible as a whole by the preceding paragraph. The original self Ext in degree one at each corner has dimension 16. This follows from the graph being a subtorus with a complementary product in the original coordinates, eight scalar and eight normal directions. On the transformed simple bundle all 16 scalar \(H^1(\mathcal O)\) classes inject by trace. They account for the whole space. Consequently the transported loops are diagonal on the original threefold multiplicity factors and scalar on the additional identical line copies.

Use one system for each of the \(1935360\) maps. Translate the different systems independently before tensoring. Distinct tuples of their corner labels give distinct total line types for a generic choice. If their slopes sum equally, one tuple component still has different slope. Varying its translation changes the ratio by a nonconstant map to the dual torus. There are finitely many coincidences to avoid. Multiplicities inside a corner are retained. Sum the odd operators, allowing each factor its own nonzero scalar multiplier. The square is zero.

At fixed total type every nonloop transition changes just one factor. Canceling the unchanged lines recovers the corresponding factor's coefficient matrices tensored with identities. The loops at that type are sums of commuting diagonal matrices. Choose the factor multipliers generically. Two tuples of loop eigenvalue vectors differing in some factor then have different vector sums, because the excluded coincidences are finitely many proper linear conditions. A generic scalar linear functional on the summed loop vector separates these sums. Polynomial interpolation recovers each individual factor's loop matrices on that type, with no need to distinguish identical joint eigenvalues. Summing the local operators over unchanged types recovers each factor's arrow matrices and projectors. Each generates a full matrix algebra by irreducibility over \(\mathbb C\), hence so does their tensor product. This proves irreducibility of the entire construction. The rank after taking the tensor is \(10450944^{1935360}\). This is an existence argument using finite products, with the large rank specified by formula.

## What the improvement measures

The first characters vanish, so \(\operatorname{ch}_2/\operatorname{rk}\) adds under tensor product. Common multipliers from pullbacks and the number of factors do not change the trace ray. For a block-scalar operator the squared cosine with \(Z\) is
\[
 \frac{(48\tau_0-8\tau_1+8\tau_2)^2}
 {7680(\tau_0^2+\tau_1^2/21+\tau_2^2/63+\tau_3^2/35)}.
\]
The new value is \(83167/87104\) and the remaining loss is \(3937/87104\). The corresponding four-cycle limit was \(1029/1168\). The fraction measures squared norm after projection. It is not a fraction of the seven period dimensions.

In fact the unaveraged Gram on the five active lowerings has rank three. Its null vectors are the second axis and the sum of the last three, in addition to the two automatic axes. The null vectors of this Gram are exactly the directions annihilating the second character. One direction of this assertion is the twice-applied trace identity. The other follows from (5) of the trace theorem, since vanishing norm makes the central class exact and all its traces zero. After averaging, the seven lowered quartics have positive scalar Gram, with diagonal 2,041,251,840 for the integer ray scaled by 2520. Thus the average has no surviving horizontal direction. In particular this improvement does not give full propagation.
