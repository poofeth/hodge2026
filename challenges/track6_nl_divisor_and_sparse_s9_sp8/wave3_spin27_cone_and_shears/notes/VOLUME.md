# Why changing the local equations cannot supply the fifth matrix

The separated equations in [the site proof](SITES.md) are enough. We will not need the ranks in the original probability law, the particular arrows of a site, or a classification of local exact classes.

## Pass to a quotient

Use the graph coordinates of that proof. Put \(W=\bigoplus W_i\), with the direct sum symplectic form \(\omega\) given in each pair of coordinates \(x_i,y_i\) by the standard alternating matrix. Restrict the first row of the changed graph coordinates to \(\operatorname{im} U\). Its inverse image is a coisotropic subspace \(N\subset W\), with null space \(K=N^\omega\). There is a symplectic quotient \(\pi:N\to W_0=N/K\) of dimension 16 up to the common multiplier. In changed coordinates it takes \((Ux_0,y)\) to \((x_0,U^t y)\), with any common symmetric shift included in the second component. At a tuple of graphs put
\[
                Z_G=N\cap\bigoplus_i G_i .
\]
Regularity gives \(K\cap Z_G=0\), and \(Z_G\) maps isomorphically to the graph of \(V_S\) in \(W_0\). Its spatial rows are given by \(Z_S\) from the site proof. We use a weaker rank condition than surjectivity at every tuple. For each \(i\) it suffices to have **some** spectator tuple where \(Z_G\) projects onto \(G_i\). This works then for all labels at \(i\) by [the rank formula](CUTS.md). The spectator tuple can be different for every site. A [grouping argument](GROUPS.md) supplies the hypothesis with changes of site size for arbitrary real reductions of full four-coordinate lists.

For each active axis \(C\), put \(Q_0=2 x_0^t C y_0\). Reading the two-form identity (5) of the site proof as an identity of symmetric matrices gives
\[
              \pi^*Q_0\big|_{Z_G}=\sum_i H_i(G_i)\big|_{Z_G},          \tag{1}
\]
where \(H_i(G_i)\) is a quadratic form on \(G_i\), pulled by projection. Its covectors use only the local step directions. More precisely their span is contained in the annihilator of the common intersection \(L_i=\bigcap_{G_i}G_i\) of the occurring graphs. Indeed a step at that site is a rank-one difference of slopes, and the covector defining this difference kills the first coordinate of every vector in the intersection.

Here we use that every combination of site labels occurs. Each of the five independent choices in the site proof gives (1). Take real parts and linear combinations to use any desired real basis of the five-dimensional space.

## Remove fixed directions

Put \(L=\bigoplus_i L_i\). Then \(L\cap N=0\). Otherwise its nonzero image in the quotient would be on all output graphs. The common first coordinate would be nonzero, and all slopes would have the same value there. The character is centered, so that value is zero. This would support it on a proper common subspace, impossible for a nonzero multiple of the target by [the full-rank contraction](TRACE_BOUND.md).

Work in \(W'=L^\omega/L=\bigoplus_i L_i^\omega/L_i\). Both \(N\cap L^\omega\) and \(K\cap L^\omega\) embed there. Their dimensions are \(\dim N-\dim L\) and \(\dim K-\dim L\), respectively, because \(K\) pairs onto \(L^*\) by \(N\cap L=0\). The first is still coisotropic with null space the second. Its quotient is unchanged, since any element of \(N\) can be adjusted by \(K\) to lie in \(L^\omega\). The graphs in the new sites are \(G_i/L_i\). Their span is all of each new site since \((\sum G_i)^\omega=L_i\). The intersections \(Z_G\) are identified with their images, the required individual surjections persist and (1) descends. Drop any zero sites. We can therefore assume that the graphs span their respective spaces.

## A spanning observation

With some sites \(A\) free and fixed graphs on the remaining sites put
\[
 M_A=N\cap\left(\bigoplus_{i\in A}W_i\oplus
                              \bigoplus_{j\notin A}G_j\right).
\]
The spaces \(Z_G\) as the labels in \(A\) vary span \(M_A\), even when ranks drop. Choose base graphs \(G_i^0\) in \(A\). Projection of \(M_A\) to \(\bigoplus_{i\in A} W_i/G_i^0\) has kernel the base \(Z_G\). Work in common graph coordinates, which exist by choosing a Lagrangian complement transverse to the finite set. To see existence, fix any Euclidean compatible complex structure and a reference Lagrangian. Its scalar rotations are transverse to any one graph except finitely many angles, by the graph determinant polynomial or the unitary eigenvalues. For the latter proof, the antilinear orthogonal reflections in the two real Lagrangians have unitary product. A common vector forces the rotation phase squared to be an eigenvalue.

Vary just one \(i\in A\) along a path from the base label. Write each slope increment as \(a v v^t\) with \(a\ne0\). In \(W_i/G_i^0\) the image of a vector on the new graph is the sum of the increments so far applied to its first coordinate. The last increment has nonzero value on some vector of the new \(Z_G\). Otherwise \(Z_G\) lies on the previous graph as well, giving the same output on a transition, impossible since the transition occurs for every choice of spectators. Subtracting earlier directions inductively gives \(v\) in the span of the images. These directions span \(W_i/G_i^0\), since their common annihilator would give a common graph vector. Varying each site alone therefore proves the spanning observation.

## Extend the quadratic forms

For each \(i\) choose spectators giving the stated full rank there. Write \(M_i=M_{\{i\}}\). Define on this particular \(M_i\)
\[
                 R_i=\pi^*Q_0-\sum_{j\ne i}H_j(G_j).
\]
Projection \(M_i\to W_i\) is onto, since the images of \(Z_G\) contain every \(G_i\). On each such \(Z_G\) the form \(R_i\) is pulled back from \(G_i\) by (1). The kernel of projection is common to them. By polarization it is orthogonal for \(R_i\) to their span. Thus \(R_i\) comes from a unique quadratic \(Q_i\) on \(W_i\), restricting to \(H_i(G_i)\) on each graph.

Subtract all the resulting \(Q_i\) at once, writing \(R=\pi^*Q_0-\sum_i Q_i\) on \(N\). It vanishes on every \(Z_G\), and on each \(M_i\) for the spectators used to construct \(Q_i\) since the other \(Q_j\) restrict to \(H_j\). We verify that it vanishes on **every** \(M_i\). For any spectators, \(R|_{M_i}\) descends to a quadratic on its image \(E_i\subset W_i\), by the common kernel and spanning argument. Change one spectator \(j\) along an actual transition from a choice where the restriction is zero. In the new \(M_i\) the intersection with the old \(M_i\) is cut out by just the equation of the \(j\)-step. Its image in the new \(E_i\) has codimension at most one. If it is all of \(E_i\) we are done. Otherwise the descended form vanishes on a hyperplane \(\ker h\), so factors as \(h l\) for a linear \(l\). The pullback of \(h\) is proportional to the equation of the step, hence is nonzero on each \(Z_G\) for these spectators as \(G_i\) varies. Therefore \(l\) vanishes on the images of all these \(Z_G\). They span \(E_i\), proving the assertion by connectedness.

It remains to exclude a purely mixed quadratic. Use a base graph at each site and the quotient coordinates \(y_i\) in \(W_i/G_i^0\) above. The base \(Z_G\) is orthogonal for \(R\) to every \(M_i\) at this base, and these spaces together span \(N\). Thus \(R\) descends to the direct sum of the quotient coordinates. Its diagonal terms are zero since each \(M_i\) maps onto its whole coordinate. For a mixed block \(B_{ij}\), move \(i,j\) along any two paths starting at the base, with respective step directions \(v_p,w_q\). We claim that \(B_{ij}(v_p,w_q)=0\) by induction on \(p+q\). On the tuple after the indicated two prefixes, \(y_i,y_j\) are sums of directions through \(p,q\) with linear coefficients. All pairings except the last one vanish by induction. Each last coefficient is a nonzero linear form on the same \(Z_G\), since both transitions survive. Their product cannot be identically zero. The vanishing of \(R\) there proves the claim. The directions span both quotients. This proves
\[
                     \pi^*Q_0=\left.\sum_i Q_i\right|_N .             \tag{2}
\]
The extension uses only actual surviving transitions and one full projection per site. It does not require a common tuple of full projections or uniqueness of a quadratic on a union of Lagrangians.

## The dimension obstruction

Use the five matrices \(C_j=XII,ZII,JJI,JXJ,JZJ\), in the notation of [the directional test](DIRECTIONS.md). Convert the five forms in (2) to endomorphisms using the inverse alternating matrices. Include the common multiplier in their normalization so that the quotient endomorphisms are
\[
                     T_j=\operatorname{diag}(-C_j,C_j).
\]
Each of the five ambient endomorphisms is a direct sum of Hamiltonian operators on the sites. Each preserves \(K\) and \(N\), because its defining form pairs \(K\) to zero against \(N\), and it induces the specified \(T_j\) on the quotient.

Consider the five operators as generators of a real associative algebra, without imposing any relations on the site operators. Either eight-dimensional component of the output is simple. Indeed \(C_1\) splits it into its two eigenspaces, exchanged by \(C_2\). On the positive eigenspace the two operators \(C_2C_3,C_2C_4\) anticommute and square to \(-I\). Any nonzero vector there and its images under those operators and their product are orthogonal and nonzero, giving the full four dimensions. An invariant subspace containing a nonzero vector has to contain both eigenspaces.

This simple component must occur as a subquotient of **one** site. Intersect \(N\) with the successive partial sums of the \(W_i\), and map to the component in question. At the first nonzero image the map is surjective and kills the preceding intersection. The intervening quotient of intersections embeds in that site.

For five operators \(A_j\) on this site form
\[
  B=\frac1{120}\sum_{\sigma\in S_5}\operatorname{sgn}(\sigma)
        A_{\sigma(1)} A_{\sigma(2)} A_{\sigma(3)} A_{\sigma(4)} A_{\sigma(5)}.
\]
It is Hamiltonian. Taking the symplectic adjoint gives five minus signs, and reversing five factors is an even permutation. Thus \(B\) is similar to \(-B^t\). The characteristic polynomial on the simple subquotient divides that on the site. On the subquotient, \(B=\pm I_8\) since the five matrices anticommute and \(C_1\cdots C_5=\pm I_8\). The eigenvalues \(1,-1\) therefore each have algebraic multiplicity at least eight on the site. This demands at least 16 real dimensions there, contradicting \(2n_i<16\). It is essential to use the alternating sum, since the site operators themselves need not anticommute.

## Coupled supports covered by this argument

The [integer check](verify_72_volume.py) includes the five matrices, the adjoint sign for arbitrary Hamiltonian samples and two tests of the step hypothesis. For three untransformed four-coordinate sites take the rows \((I,0),(0,I),(I,I)\). Each pair projects isomorphically. A difference between outputs is
\[
         \begin{pmatrix} A+D&D\\ D&B+D\end{pmatrix}
\]
where \(A,B,D\) are differences of the respective symmetric orthogonal involutions. A zero difference forces all three to vanish. If its rank is one and \(D\ne0\), symmetry of the off-diagonal block forces the two parts of its defining vector to be proportional. Then all nonzero differences are on the same real line, with eigenvalues \(2\) or \(-2\) since the projections differ by rank one. The scalar equation \(ab+ad+bd=0\) is impossible with two or three nonzero entries of that size. The case \(D=0\) follows by block diagonality. This covers arbitrary replacements of the arrows and weights on any subset of the \(48^3\) corners.

There are also rational examples with any number \(m\ge 2\) of the four-coordinate sites. Number the sites from 1 and give them rows \(t^{i-1}(I,iI)\), with \(t=1/(1200m^5)\). Distinct pairs again have full rank. Multiply output differences by 12 to clear the input denominators. A nonzero difference has a first nonzero coefficient, at the first changed site. If its rank is at least two, a two-row minor has a nonzero leading coefficient. If it has rank one and there is a later changed site, take the first such later site. Its coefficient is nonzero as a quadratic form on the kernel of the leading rank-one term, by pair surjectivity. Hence the matrix of two-row minors has nonzero cross coefficient at the sum of these first two degrees. This can be seen in a basis with only the first diagonal entry of the first coefficient nonzero. There is no earlier nonzero term in these minors. The sum of the absolute coefficients of any entry is at most \(24m^3\), and each coefficient of a two-row minor has absolute value at most \(1152m^5\), by counting at most \(m\) pairs at a fixed degree. These are integer polynomials. After the leading nonzero coefficient the entire scaled tail is smaller than one, including for the entries. Thus there are no unintended equalities or rank-one differences. A regular final change of output graph coordinates preserves the rank of every difference and the row ranks of every pair.

This proof uses the individual rank condition above, the condition on step directions, one tuple per line type and arrows changing single sites. It does not restrict an eight-coordinate input, or an arrow connecting unrelated tuples after a special projection has made them adjacent. For the original weighted product, arbitrary real projections, including rank loss, are covered separately by [the full coupling result](ARBITRARY.md).
