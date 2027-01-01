# Compatible one-forms through arbitrary common changes of graph coordinates

The direct-sum exclusion of [the linear test](LINEAR.md) holds through **every** regular common symplectic change of graph coordinates, including those that mix all five Clifford directions. It permits arbitrary multiplicities, coincidences of step directions, loops and multiple-site changes that respect (1) there. More generally, for a coupled reduction it suffices that the projection of its null space to each site be isotropic. We prove a rank test that also applies without any preassigned sites.

## Three moments of one assignment

Use the real symmetric chart of the linear test. Assume an irreducible solution at nonzero equality. Write \(V\) for the random slope matrix with the rank probabilities, and \(f\in\mathbb R^8\) for any compatible assignment. We use \(f\) as an antiholomorphic form in the first group. Rescale the slopes to have the second character \(Z\) per unit rank. Use the Gaussian \(G\) of [the covariance calculation](FOURTH.md), with variance 3 on the identity and the five axes, 1 on the other 30 orthogonal symmetric Pauli matrices in coefficient coordinates. Its covariance is nonsingular.

For each \(f\) there are unique vectors \(p_f,u_f,r_f\) such that the following replacement is valid in expectations of exterior words. In each row of this table take the product of \(f\) with exactly \(k\) entries of \(V\) acting as translation one-forms in either elliptic group. Use arbitrary input vectors. Wedge the output forms within each group.

| \(k\) | Replace all \(V\) by \(G\), and \(f\) by |
| ---: | :--- |
| 1 | \(G p_f\) |
| 2 | \(u_f\) |
| 3 | \(G r_f\) |

The vectors are real and linear in \(f\). For \(f=a+V b\) we have \(p_f=b\) and \(u_f=a\). This follows from the target covariance and the vanishing of the third character. The latter reads the third moments here with the indicated exterior antisymmetrizations.

Here are details of the dimension argument. Write \(h_V\) for the two-form of the line. In each degree the form
\[
                      E[h_V^k f/k!]
\]
has bidegree \((k,k+1)\). All eight lowerings of [the relation proof](RELATIONS.md) annihilate it. Indeed each acts on the first factor by inserting its two-form obstruction, which is exact for the arrow differential by the trace theorem, or zero for the automatic direction. The assignment \(f\) in the diagonal algebra is closed by compatibility, as are the scalar and translation entries. Tracing kills the boundary. This only uses closure, so the assignment need not commute with unused Ext spaces.

In the doubled weights of type \(D_5\), take the first coordinate to be antiholomorphic degree minus holomorphic degree. Choose positive roots so that the eight lowerings are the raising root spaces with positive first coordinate. The common kernel in this bidegree is stable under the remaining \(\mathfrak{so}_8\). Its highest vectors for that algebra are highest vectors for the full algebra. Dominance forces the five doubled coordinates to be
\[
                          (1,1,1,1,\pm1).
\]
Indeed all coordinates are odd in odd exterior degree and the first bounds the absolute values of all the others. These are the two half-spin modules, each with an eight-dimensional top part for this grading. Among the two copies of the original half-spin representation taken together, the multiplicities in exterior degrees \(1,3,5,7\) are respectively
\((2,0),(0,2),(2,0),(0,2)\)
for these two highest weights, up to exchanging signs. [Verifier 75](verify_75_odd.py) uses the Weyl alternating sum, with all 1,920 signed permutations. This bounds the desired kernel by 16 in each degree. In degree seven the relevant weight occurs 15,252 times before taking highest vectors. Using that weight count alone would give a different answer.

The table gives 16 independent solutions by using its proposed right side in either of the two antiholomorphic groups. For even \(k\) they are fixed one-forms times a component of \(E[e^{h_G}]=e^Z\). For odd \(k\) they are obtained by contracting a holomorphic slot of the next component, up to a fixed nonzero scalar and the sign of the group. Both operations preserve annihilation by the lowerings since a holomorphic contraction commutes with them. The Gaussian exponential follows by Wick's rule and [the integer check of the second character](receipts/09_limit.json).

To see independence, the two groups have different excess antiholomorphic degrees in the two spatial blocks. Within one group, the case \(k=1\) follows by using the other group for the one translation and the nonsingular covariance. For \(k=2\) use both translations in the other group. The second minor with zero-based rows and columns 0 and 4 has mean \(-6\) in Gaussian units. The adjacent 0 and 1 minor has mean zero. For \(k=3\) take one translation \(Gv\) in the group of \(G r\) and two in the other group. For \(r\ne0\) choose \(v\) independent of \(r\). A nonzero component of \(Gv\wedge Gr\) is a linear combination of second minors, and its mean square is positive by full Gaussian support. This proves independence and hence the table. The statement for \(k=0\) is just the ordinary mean. Reading the exterior coefficients of \(h_V^k f\) gives precisely the indicated wedge conventions, with the same signs on both sides.

## A rank test on any collection of assignments

Take constant columns \(a_l,b_l\) and compatible columns \(f_l\) for \(1\le l\le n\). Suppose
\[
                       \sum_l(a_l+V b_l)\wedge f_l=0                \tag{1}
\]
at every vertex, as a spatial bivector in one elliptic group. Let \(A,B,P,U,R\) be the matrices with columns \(a_l,b_l,p_{f_l},u_{f_l},r_{f_l}\). Then
\[
 AP^t-UB^t=cI,\qquad AU^t=UA^t,\qquad BR^t=RB^t.                   \tag{2}
\]
To see the first, multiply (1) by one arbitrary translation in the other group and take the mean. By the first two rows of the table the result tests the alternating part of \((AP^t-UB^t)G\) against every entry of \(G\). The covariance is nonsingular on symmetric matrices. The only matrices whose products with every symmetric matrix are symmetric are scalars, as follows by using the identity and all rank-one projections.

Now multiply (1) by two translations in the other group. By the last two rows we get
\[
             E[(D+G L G)\otimes\Lambda^2G]=0,\qquad
                D=AU^t-UA^t,\qquad L=BR^t-RB^t.
\]
Both matrices are skew. Each entry of \(G L G\) lies in the span of second minors. Thus each is a multiple of the same polynomial, the orthogonal projection of 1 onto that span. Here orthogonality uses the real Gaussian expectation, positive definite on polynomials. Equality almost surely is polynomial equality. If \(L\ne0\), the matrices \(G L G\) cannot all lie on one line. Restrict \(G\) to rank-two orthogonal projections onto different two-planes where the alternating form of \(L\) is nonzero. The resulting matrices have different images. This proves \(L=0\). The projection of 1 is nonzero, giving \(D=0\). The [integer receipt](receipts/75_odd.json) also certifies ranks 63 and 56 for these two linear systems, using the covariance and signed fourth moments modulo 1009.

If \(c\ne0\) then **\(n\ge8\)**. Indeed \(U(\operatorname{im} A^t)\subseteq\operatorname{im} A\) by the middle identity in (2). Hence
\[
       \operatorname{im}(AP^t-UB^t)
           \subseteq \operatorname{im} A+U(\ker A)
\]
has dimension at most \(\operatorname{rank} A+\dim\ker A=n\). The first identity alone would not suffice. In the [negative control](receipts/75_odd.json) the first and last four coordinate columns give \(A=P\) and \(B=-U\), respectively. The scalar is 1 with just four columns, and the middle identity fails.

## Applying the test

The rule assigning \(AP^t-UB^t\) to (1) is linear on tensors with a fixed graph coordinate on the first side. It respects the alternating product when both sides are fixed graph coordinates, in the following precise sense. For \(g=a+Vb,\ f=c+Vd\) the matrix is \(a d^t-c b^t\), antisymmetric under interchange of the two forms. More generally, let \(N\to W_0\) be a symplectic quotient with kernel \(K\) as in [the quotient proof](VOLUME.md). Suppose the evaluation on each output graph lifts linearly to \(N\), and every linear coordinate on \(N\) gives a compatible one-form. A fixed graph coordinate is the restriction of a linear form on \(W_0\). If a sum of wedges with such a first factor vanishes already on \(N\), its assigned matrix is zero. Indeed split \(N^*\) into \(W_0^*\) and a complement. All terms involving that complement must cancel by bilinearity. The remaining expression is a relation in \(\Lambda^2 W_0^*\), where the rule is alternating. Consequently the pullback of the output symplectic form always has assigned matrix \(I\), up to a common nonzero multiplier, by the expression \(\sum_l dx_l\wedge dy_l\).

Two applications follow.

1. In a common graph chart write \(X=a+bV,\ Y=c+dV,\ S=Y X^{-1}\), with the graph change symplectic up to scale. Suppose \(S\) is a sum of symmetric contributions \(E_i D_{i,s} E_i^t\), each \(E_i\) having fewer than eight columns. Symmetric constants can be split into rank-one contributions. Require each summand's change to have image in the actual step line in this chart. For the \(i\)-th relation use the rows of \(E_i^t X\) on the first side and of \(D_{i,s} E_i^t X\) on the second, using independent columns of \(E_i\). These second rows are compatible by the inverse difference identity, exactly as in the transport in [the linear proof](LINEAR.md). The sum of wedges within this site vanishes by symmetry. Its assigned scalar is zero by the column bound. Summing would give zero on the wedge of the rows of \(X\) with the rows of \(Y\), since \(Y=SX\) pointwise. Yet the assigned matrix there is \(a^t d-c^t b\), a nonzero multiple of the identity. This is the contradiction.
2. In a coupled reduction suppose each site has size below eight and the projection of \(K\) into \(W_i\) is isotropic. Choose symplectic coordinates there making that projection vertical. Each horizontal row is then a fixed output coordinate on \(N\), since it kills \(K\). The vertical rows are compatible whenever a step changes only one site. Indeed the lifts of the two adjacent output graphs agree on their intersection. Their common subspace comes from imposing one local step hyperplane, which cuts out the entire output intersection by regularity and nonvanishing of the step. Therefore each site's symplectic form is a relation (1) of size below eight. The sum is the pulled output symplectic form, again a contradiction. This proof uses neither injectivity of the site labels nor noncoincidence of directions across sites. It works whenever the lifts agree on the intersection for each used edge.

The second argument also permits grouping sites when the whole group has size below eight and the projection to the group is isotropic. More general reductions can have projections of \(K\) that are symplectic. Those need a separate argument such as [the site proof](SITES.md).
