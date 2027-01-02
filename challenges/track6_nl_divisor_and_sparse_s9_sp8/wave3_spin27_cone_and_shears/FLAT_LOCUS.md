# When the Euler characteristic can vanish

Let \(B\) be a complex abelian variety of dimension \(2n\) with a flat hyperkahler structure. Let \(G\) be a nonzero bundle with a unitary hyperholomorphic connection. Write \(P_\xi\) for a flat twist, \(\xi\in\widehat B\), and put
\[
     T=R\Phi(G)[n],\qquad
     T_\xi^j=H^{n+j}(B,G\otimes P_\xi).
\]
Here \(\Phi\) uses the Poincare line and \(T_\xi^j\) denotes cohomology of the **derived fiber**. Then

1. At a general flat twist only middle cohomology can occur. Thus \((-1)^n\chi(G)\ge0\).
2. If \(G\) is simple, the support of \(T\) is a single translate of an abelian subvariety. If \(\chi(G)=0\), there is a positive-dimensional subtorus of translations preserving \(G\) up to isomorphism. Its tangent space is quaternionic. In particular all contractions of the Chern character along that space vanish.
3. If \(G\) is simple and \(\chi(G)\ne0\), then \(T\) is a bundle in degree zero off a subset of codimension at least four. On each stratum of jumping total cohomology of codimension \(c\), the nonzero degrees of \(T_\xi\) satisfy \(2|j|\le c-2\).

Here and below simplicity means scalar endomorphisms. In this setting it is equivalent to stability for the metric. The corresponding [test on the original quivers](FULL_MINORS.md) uses restrictions of the stable realization to quaternionic subtori. A degree-four version only using one two-plane appeared in [the plane calculation](PLANE_ENERGY.md).

## Cup products and the local complex

Let \(Q=H^1(B,\mathcal O_B)\). At any point \(\xi\), let \(M\) be the graded vector space \(T_\xi^\bullet\), with cup product operators \(e_u\) for \(u\in Q\). Its grading here is centered at the middle. Set
\[
               K=\{u\in Q:e_u=0 \text{ on all of }M\}.
\]
This is a quaternionic subspace for the natural antilinear structure on \(Q\). In fact, write \(F\) for the antiholomorphic symplectic form. Wedging with \(F\) and the adjoint contraction \(\Lambda\) preserve harmonic representatives, by the hyperholomorphic curvature calculation of [the trace proof](TRACE_BOUND.md). The same Laplacian argument works on \(G\otimes P_\xi\) itself. On forms the commutator of \(\Lambda\) with wedging by \(u\) is, up to sign, the adjoint of wedging by its quaternionic partner. Compress to the harmonic spaces. Since \(\Lambda\) commutes with harmonic projection, this gives the commutator identity for the cup operators. The assertion about \(K\) follows by adjunction. Also the usual exterior Lefschetz isomorphisms restrict to
\[
                              F^j:M^{-j}\simeq M^j
                              \quad (0\le j\le n).                    \tag{1}
\]

Use additive flat coordinates \(t\in Q\) centered at \(\xi\). Over the completed local ring the complex \(T\) is represented by
\[
                            (M\otimes\mathbb C[[t]], e_t).             \tag{2}
\]
Here are details to ensure linearity to all orders. The family of flat lines has Dolbeault operator at the given line plus wedge by the constant representative of \(t\), by the exponential description of \(\operatorname{Pic}^0\). A line factor from the local base can be trivialized. On the forms with values in \(G\otimes P_\xi\) use \(D=\bar\partial\) and its quaternionic partner \(D'\) as in [Wave 2, Section 2 of the curved proof](../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md). The two Laplacians agree, their differentials anticommute and \(\{D^*,D'\}=0\). In particular
\[
             \ker D'\ \longrightarrow\ \text{all forms},\qquad
             \ker D'\ \longrightarrow\ \ker D'/\operatorname{im}D'
\]
are quasi-isomorphisms for \(D\), with zero induced differential on the last space. Indeed harmonic representatives are common and \(D^*\) times the Green operator contracts the \(D\)-complex on \(\operatorname{im}D'\). The maps commute with wedge by constant scalar forms because \(D'\) anticommutes with their degree-one actions. The last space identifies with \(M\), up to the common shift, and the scalar action there is cup product.

Now use \(D+e_t\) on the complexes over finite thickenings. The same maps are quasi-isomorphisms by filtering by powers of the parameter ideal. Dolbeault resolution computes the derived direct image on each finite thickening. This also gives the algebraic transform there by projective GAGA and base change. Pass to the completed free models. For clarity, compatible isomorphisms of perfect complexes on the thickenings give an isomorphism on the complete ring. The Hom groups are computed by finite free complexes, with the inverse limit exact sequence and the descending chain condition at each finite order. An isomorphism on the residue fiber tests the lifted map. This proves (2). In particular an unknown higher term in the local differential cannot produce an extra component in the argument below.

## The strata and the possible end degrees

Stratify by the total dimension \(b(\xi)=\sum_j\dim T_\xi^j\). It is upper semicontinuous, with finitely many values by properness and perfection. A stratum is smooth near each of its points and its tangent space at \(\xi\) is precisely \(K\). Indeed use a finite free model with differentials zero at the point, obtained by canceling invertible entries. The locus of total dimension at least \(b(\xi)\) is locally the common zero locus of all entries of the differentials. In the completion these give exactly the linear subspace \(K\) by (2). Minimal free complexes representing the same perfect complex over a local ring are isomorphic, by reducing a homotopy equivalence modulo its maximal ideal and applying Nakayama. Thus the entry ideals agree. This proves smoothness and the tangent statement, and also equality with the linear germ in the additive analytic coordinates. For the latter, the analytic entries vanish on \(K\) by their Taylor series and dimensions agree. Along a stratum the individual dimensions are locally constant by upper semicontinuity and constancy of the sum.

A connected piece is open in a translate of an abelian subvariety. Indeed locally it is an affine subspace in additive coordinates. Its irreducible algebraic closure has the same dimension. Small translations along the subspace preserve that closure by the common open germ. The connected stabilizer then gives an abelian subvariety with precisely this tangent space. These conclusions also show that the open stratum has \(K=Q\), so (1) proves assertion 1.

At a stratum of codimension \(2d\) the operators factor through the exterior algebra of \(Q/K\), of dimension \(2d\) in degree one. The projected symplectic form is nondegenerate, because \(K\) is quaternionic. By (1) all nonzero cohomology degrees lie in \([-d,d]\). Moreover if \(M^{-d}\ne0\), the top exterior product in the quotient maps \(M^{-d}\) isomorphically to \(M^d\). It is a nonzero scalar times \(F^d\).

## Splitting on a closed stratum

The next point is the distinction between the weak bound \(2|j|\le c\) and the strict bound in assertion 3. Add the strata in increasing order of \(b(\xi)\), starting with the open stratum. At each step use the open set consisting of strata through the new value. A connected component \(Y\) of the newly added stratum is smooth and closed in that open set. Disjoint components can be added individually. Denote the current open set by \(U\) and the immersion by \(i:Y\hookrightarrow U\), of codimension \(2d\). Use \(T\) also for the restriction to \(U\).

We claim that on this open set
\[
                 T\simeq i_* E[-d]\ \oplus T',\qquad
          E=\mathcal H^d(Li^*T),\quad
          T'|_Y\text{ has derived degrees in }[-d+1,d-1].             \tag{3}
\]
Use this for \(d>0\), allowing \(E=0\). The cohomology sheaves of \(Li^*T\) are locally free with base change since the ranks are constant. The two canonical maps used to split off the first term are
\[
 i_*\big(\mathcal H^{-d}(Li^*T)\otimes\det N_{Y/U}\big)[-d]
                 \ \xrightarrow{\alpha}\ T\
                 \xrightarrow{\beta}\ i_* E[-d] .
\]
For \(\beta\) take the projection onto top cohomology under left adjunction. For \(\alpha\) take the inclusion of bottom cohomology under right adjunction, using
\[
                i^!T=Li^*T\otimes\det N_{Y/U}[-2d].
\]
This is regular immersion duality, or the self-duality of the Koszul resolution. See [Stacks, Lemma 48.15.6](https://stacks.math.columbia.edu/tag/0BR0) and tensor with the perfect complex. These maps are defined on the entire stratum.

To check that the composite is invertible, work at any completed stalk using (2). The exterior algebra on \(Q/K\) acting on \(M^{-d}\) gives a **free summand** in \(M\). Indeed the map from the free module is injective on its top by (1), which suffices since every nonzero submodule meets the top. A complementary exterior monomial gives this last fact. The inclusion splits in the graded category. For example the exterior algebra identifies up to shift with its dual by top coefficient, so the free summand is injective. Explicitly, maps into the dual are linear functionals evaluated after multiplication, and they extend by extending linear functionals, degree by degree. Both extreme degrees are exhausted by this summand.

The free summand in (2) is just a direct sum of Koszul resolutions of the subspace \(K\), with cohomology placed in degree \(d\). On each, the two canonical maps are the isomorphisms to and from its sole cohomology sheaf, by the top and bottom positions of the Koszul complex. On the remaining summand both extremes are absent. The composite is thus an isomorphism of the displayed pushed-forward bundles in the same degree. This check at every point proves (3), including the degree statement. The global maps are needed because the choices of free summands in the local modules need not agree.

For \(T'\) the restriction homomorphism
\[
       \operatorname{End}_U(T')\longrightarrow
                       \operatorname{End}_{U\setminus Y}(T')
\]
is an isomorphism. In fact its derived endomorphism complex starts locally near \(Y\) in degree at least \(-2d+2\), by the derived fiber bound. Local cohomology of a bundle supported along \(Y\) starts in degree \(2d\) by depth, so the local cohomology of this endomorphism complex starts in degree two. This also works for Hom between two objects with that same bound. The cross Hom groups in (3) vanish by adjunction, since the two extreme degrees are absent for \(T'\).

## Simplicity and translations

By [Mukai's equivalence, Theorem 2.2](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/BDBEBAC584BE15236C2D62C383A34245/S002776300001922Xa.pdf/duality-between-dx-and-with-its-application-to-picard-sheaves.pdf), \(\operatorname{End}(T)=\operatorname{End}(G)\) on the whole dual variety. At each step endomorphisms on the previous open extend to the new one by (3), using zero on the new summand. A nonzero new summand gives at least one additional independent endomorphism. This counts contributions globally through all intersections of closures of strata.

If \(G\) is simple, there can be only one contribution. When the transform is generically nonzero, its identity is already one, and every added stratum must have \(E=0\) in (3). This gives the strict bound of assertion 3. In particular in codimension two the only possible degree is zero, which would imply the generic cohomology dimension by constancy of Euler characteristic. Thus the actual jumps have codimension at least four.

If the generic transform vanishes, it must first become nonzero along a single connected closed stratum at some stage, with just the supported term \(i_*E[-d]\) there. Indeed the remaining term would be supported on \(Y\) but have zero endomorphisms by the restriction isomorphism. At all later stages (3) has zero supported term. No point outside the closure of this first stratum can enter the support. Otherwise on an open set disjoint from that closure the same restriction isomorphism would give zero endomorphisms, by induction. This proves the support assertion.

Write that proper closure as a translate of \(S\subset\widehat B\). Any flat line on the dual trivial on \(S\) is trivial also on its translate. Tensoring \(T\) by that line therefore does not change its isomorphism class on the first open set with nonzero transform. The isomorphism extends through every subsequent stratum by the Hom version of the restriction argument, in both directions. The inverse identities persist by injectivity. Under the Fourier equivalence these twists give precisely translations by the annihilator of \(S\) in \(B\), using the biextension formula. This is a positive-dimensional subtorus. Its tangent is quaternionic by the annihilator pairing and the quaternionic tangent of \(S\).

Finally the translation derivative in every such tangent direction vanishes in \(H^1(\operatorname{End}G)\). For detail, the Hom spaces from \(G\) to its translates along this subtorus have constant dimension one. Base change gives local families of isomorphisms, which can be normalized at zero. The derivative is the contracted Atiyah class by differentiation of the transition maps. Its vanishing implies vanishing of the contracted characters by the trace formulas. This proves assertion 2.

[Check 176](receipts/176_flat_locus.json) tests the extreme cup products, the free summand and the degree bounds through complex dimension 16. It also tests a complex with both extreme generators but zero top product, where the splitting argument would be invalid.
