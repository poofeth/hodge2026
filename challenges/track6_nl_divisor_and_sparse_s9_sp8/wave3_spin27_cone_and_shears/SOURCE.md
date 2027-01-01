# The fixed determinant has a singular equisingular germ

The determinant chosen in [the compatible class construction](TOWER.md) with the original trivial source has a singular relative equisingular germ, **even after reduction**. The same holds at fixed period. The reason is independent of the first monomial missing from the period hyperplanes. In fact it uses two changes of the source with the period held fixed. It does not obstruct a smooth seven-dimensional section inside the singular space.

Here the relative space uses the prescribed family of cuts and line, and parametrizes divisors with all the given ordinary nodes persisting. It is the local relative Severi space, with the nodes optionally ordered. The Hessian at each node recovers its position uniquely. The four by four reduction presents exactly the same divisor and germ as the transverse eight by eight determinant before reduction.

## Recovering the presentation

Consider a transverse determinant \(g:E\to F\) of equal rank \(r\), with line \(L=\det F(\det E)^{-1}\). We fix extensions of these two determinant lines, with ratio the prescribed line of the divisor, and choose central identifications. Use
\[
      U=\mathcal Hom(E,F),\qquad
      S=\mathfrak{sl}(E)\oplus\mathfrak{sl}(F).
\]
Suppose the target has a sufficiently large final polar twist after fixing all other bundles. Then \(L\) is ample, \(H^1(U)=0\) and \(H^i(U^\vee)=0\) for \(0\le i\le2\). These hold for the **unreduced** presentation in [the rank-eight proof](FIXED.md).

We give the uniqueness needed in addition to the [lifting argument of Wave 2, Section 2](../../../docs/WAVE2_SPIN27_FIVEPLANE_BUNDLE_AND_FOURFOLD_GYSIN.md). The determinant resolution is
\[
 0\longrightarrow L^{-1}\longrightarrow U^\vee\longrightarrow S
   \xrightarrow{m}U\xrightarrow{\Delta} I_\Sigma L\longrightarrow0 ,
 \qquad m(a,b)=bg-ga,\quad \Delta(v)=\operatorname{tr}(\operatorname{adj}(g)v).
\]
Write \(A_0\) for the image in \(S\), \(J\) for the image in \(U\). We have \(H^i(A_0)=0\) for \(i=0,1,2\), since \(H^{\le3}(L^{-1})=0\). Consequently
\[
      H^i(S)\longrightarrow H^i(J)
        \quad\text{is an isomorphism for }i=0,1
        \quad\text{and injective for }i=2 .                           \tag{1}
\]
These statements concern ordinary cohomology on the central smooth fourfold.

Normalize the section locally in its projective space by one nonzero linear coordinate. Use presentations with exactly that determinant, scaling the matrix by a root of a unit congruent to one as necessary. Work with deformations marked at the center and changes of frames preserving the chosen determinants. With these conventions, every equisingular infinitesimal deformation has a presentation, **unique up to unique isomorphism reducing to the identity**. Here is the small-step argument.

Across a small extension the trace-free bundle obstruction pair maps by (1) to the boundary of the local determinant discrepancies. The discrepancies after subtracting the prescribed section vanish at the nodes, by the critical value calculation. Thus the boundary is zero and (1) lifts both bundles. By \(H^1(U)=0\) lift the matrix. Correct the boundary of the difference of sections by changing the bundle lifts by a class in \(H^1(S)\) using (1), and the remaining difference by an element of \(H^0(U)\). This is the prescribed-section lifting in Wave 2. It works for any fixed determinant lines extending the central ones. Local frames can have the required determinant by adjusting a diagonal entry.

For two such lifts of the same section, fix their identification at the preceding step. Their bundle differences in \(H^1(S)\) have zero image in \(H^1(J)\), because the matrix differences have zero \(\Delta\) and trivialize the image cocycle. Hence the bundle identification lifts. The remaining matrix difference lies in \(H^0(J)\), so is removed by a unique element of \(H^0(S)\). This proves the assertion by induction. It does not force a summand splitting of \(E\) or \(F\). All the statements are relative to the chosen deformation of the polarized fourfold.

## The obstructed tangent vector

Take \(E=\mathcal O^r\) with \(r=8\) and keep \(F\) fixed. Choose two classes \(\alpha,\beta\in H^1(X,\mathcal O_X)\) with nonzero cup product. We have \(h^1=16\) and \(H^2(\mathcal O_X)=\Lambda^2 H^1(\mathcal O_X)\) since restriction from the abelian variety is an isomorphism in these degrees. Write \(e_{ij}\) for matrix units and set
\[
                \xi=\alpha e_{12}+\beta e_{21}.
\]
The first-order deformation of the source with this class has fixed determinant. The matrix lifts by \(H^1(U)=0\). Its determinant is equisingular since in local Schur coordinates it remains a two by two determinant at the moving corank-two point. By uniqueness the resulting tangent vector of the divisor determines this source class.

Lifting the source through the next order requires vanishing of
\[
                 \xi^2=\alpha\beta(e_{11}-e_{22})
                              \ne0\ \text{in }H^2(\mathfrak{sl}(E)).
\]
Indeed multiplying first-order transition matrices on triple overlaps gives their cup product, which second-order terms can change only by a coboundary. A second-order change in the period cannot remove the obstruction. The first-order base motion is zero, and the trivial bundle lifts on the full family. In local coordinates the changes of the fourfold beginning in order two multiply the first-order transition corrections only in order three. Thus no equisingular lift exists through order two, even allowing arbitrary changes of the target and matrix.

On the other hand each of the two separate source changes is the tangent of an actual arc. Take additive cocycles with values in either of the two square-zero matrix lines. Adding them times a scalar to the identity gives exact unipotent transition matrices. Lift \(g\) by vanishing of \(H^1(U)\), and normalize. The linear map taking the source change to the divisor tangent has choices of matrix correction. They can be made consistently on the two arcs by lifting their first-order sections. The sum of the two tangent vectors is therefore a tangent vector of the reduced space with exactly the above source obstruction. A smooth reduced germ would integrate that sum to second order. This proves the claimed singularity. In particular surjectivity of the period tangent map in [the normal section result](JETS.md) does not give a smoothness proof.

More quantitatively, all of \(H^1(\mathfrak{sl}(E))\) is spanned by integrable one-direction changes. Rank-one square-zero matrices span \(\mathfrak{sl}_r\). The polarized obstruction takes values in \(\Lambda^2 H^1(\mathcal O_X)\otimes\mathfrak{sl}_r\) and spans that entire space since brackets span \(\mathfrak{sl}_r\). For \(r=8\) these dimensions are 1,008 and 7,560 respectively. [Check 115](receipts/115_source.json) tests the spanning sets, the odd sign and a commuting pair. The second number is the dimension of the span of the obstruction values. It is not a codimension computation for the reduced germ.

## A change of source

One can remove precisely this obstruction by using \(r\) pairwise distinct flat lines with product trivial as source. They can be taken torsion and extended to the whole small abelian family. Distinct differences have zero cohomology on \(B\). The Koszul resolution for the cuts gives zero cross first Ext on \(X\). Projectors then lift through every Artin order by eliminating the off-diagonal overlap cocycles. Individual lines of degree zero lift smoothly, since \(\operatorname{Pic}^0(X)\) comes from the dual abelian family, with the infinitesimal assertion also following from the degree-one and degree-two cohomology isomorphisms. Retain product one by choosing the last line. All these source choices can be made before the final twist. A matrix from these lines with the desired transversality exists by generation. Its Chern class calculation is unchanged.

For rank eight use any four of the source lines for the first everywhere independent columns, if a four by four presentation is wanted. The four remaining lines supply the smaller source. The [single ambient bundle construction](ONE_BUNDLE.md) instead starts directly with four lines and keeps the high-twist hypotheses already in size four.
