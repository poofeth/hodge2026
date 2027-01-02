# A split polar monad must already contain a seven-direction solution

Let \(B=E_i^{16}\) and \(X\subset B\) be the marked product and its smooth fourfold cut. Measure slope in units of \(\theta\). A building block at level \(s\) here is a stable bundle \(D\) on \(B\) with unitary connection such that, after subtracting the scalar curvature of \(s\theta\), its curvature is hyperholomorphic. We allow a rational \(s\). Equivalently one can do the subtraction by a line twist on a multiplication cover. The level is the slope, since hyperholomorphic curvature has zero mean.

Take a central complex \(P\) on \(B\) with terms direct sums of these blocks. Suppose the range of its term degrees has length at most six, meaning largest minus smallest at most six. This includes every three-term monad. Assume
\[
                 \operatorname{ch}_2(P)=bZ,\quad b\ne0 ,
\]
and assume \(P\) lifts to first order separately in each of the seven graph coordinates. Then **a stable block of the presentation, after the scalar correction and possibly taking a stable factor on a cover, is a nonzero solution of the full seven-direction character problem**.

For the problem on \(X\), two versions suffice.

1. If only the maps and the deformation of the cohomology bundle are given on \(X\), the Hom vanishing (3) in [the two-half test](HALVES.md) suffices for a three-term monad. Then the ambient complex is obtained at the center, the product is zero and the lift exists by the Ext comparison. The second character upstairs is determined by restriction.
2. There is also a version using only the restrictions of the blocks to \(X\). Require each to stay stable there, and require
\[
        \operatorname{Ext}^{1+i-j}_X(D_i,D_j)=0                       \tag{1}
\]
from every higher-level block in term degree \(i\) to every lower-level block in term degree \(j\). Negative Ext between bundles is zero. Here blocks isomorphic on the fourfold are taken as one type at that level. In this version no extension of the maps to \(B\) is needed. Use the same second character and first-order hypotheses on the complex on \(X\).

There is **no spacing condition at all on \(B\)**. In particular no split presentation solely by polar shifts of projectively flat hyperholomorphic blocks can work in these settings. This exclusion concerns the actual complex and its deformation, irrespective of ranks, high positive target powers, and choices of maps with zero product. A signed class by itself need not meet any of these conditions.

## The vanishing between levels

For two blocks of levels \(s>s'\), the curvature of the Hom bundle from the higher to the lower is hyperholomorphic up to the scalar \((s'-s)\theta\). It has
\[
                 H^q(B,D_s^\vee\otimes D_{s'})=0\quad (q<8).         \tag{2}
\]
Here is the flat metric argument. For a bundle with normalized scalar part \(u\theta\) and other curvature quaternionically invariant take the two Dolbeault operators \(D,D'\) in [the Wave 2 calculation](../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md). The rough terms in their Laplacians differ by the trace of the curvature. The wedge and contraction terms agree for the hyperholomorphic part, and the scalar contributes a multiple of the degree operator. More explicitly choose the positive curvature convention \([\nabla_i,\nabla_{\bar j}]=c u\delta_{ij}\) for that part, \(c>0\). The rough difference for \(\Delta_D-\Delta_{D'}\) is \(-16cu\), and the wedge and contraction difference is \(2cu\sum e_i\iota_i\). Thus in degree \(q\)
\[
                  \Delta_D=\Delta_{D'}+2cu(q-8).
\]
For \(u<0\) this gives (2) by positivity. This is the flat instance of the [quaternionic Kodaira identity in Verbitsky, Section 3](https://arxiv.org/pdf/math/0604303). The direct computation avoids assuming that a general curvature has zero noninvariant part. Here this is required after scalar subtraction.

The differential has no component from a higher polar level to a lower one. On \(B\) this follows from (2). On \(X\) it follows from stability and slopes. Thus the sums of all blocks above any cut in the ordered levels are subcomplexes.

## Why a lift must detect the diagonal

Let \(\mathcal E\) be the complex of endomorphisms of \(P\) and let \(\mathcal U\subset\mathcal E\) be the subcomplex preserving the filtration by high levels. The quotient is filtered with pieces Hom complexes between the graded complexes from higher to lower. Indeed assign consecutive integer indices to the levels in decreasing order and filter the quotient by the largest allowed downward displacement. Commuting with the differential cannot increase this displacement. At fixed displacement the differential uses only the two diagonal complexes. From term degrees \(i,j\) the contribution to first hypercohomology uses ordinary Ext of degree \(1+i-j\le7\). By (2), or by (1) on \(X\),
\[
            \mathbb H^1(\mathcal E/\mathcal U)=0,\qquad
            \mathbb H^2(\mathcal U)\longrightarrow
                   \mathbb H^2(\mathcal E)\text{ is injective}.         \tag{3}
\]

To see the effect on the obstruction, choose a smooth connection in each term preserving the level splitting and compatible with the given holomorphic structure. In the Dolbeault resolution use the sum of \(\bar\partial\) and the complex differential as the total differential. Lift it over the dual numbers by the change in the scalar Dolbeault operator using those connections, retaining the bundle maps in smooth frames. Its square to first order is a degree-two cocycle in \(\mathcal U\). Its image in \(\mathcal E\) is the usual obstruction. In detail, write the first change as the Kodaira-Spencer form acting on the connection. Commutation with the total differential gives the contraction of the Atiyah class, including the connection derivative of the maps in consecutive terms. It is linear over functions by first-order integrability of the scalar symbol, is closed by the commutator identity, and changing a lift by an endomorphism changes the error by its differential. Equivalently this is the local lifted-differential construction of [Lieblich, Sections 3.2 to 3.4](https://arxiv.org/pdf/math/0502198#page=12). A lift in the derived category suffices for vanishing. The construction restricts on every diagonal to the obstruction for that graded complex.

By (3) the filtered error is a boundary. Projecting to each diagonal shows that the individual **graded complex** has zero obstruction. This does not require a lift of any one of the original matrices with its original source and target fixed. It is important to take the quotient by the filtration-preserving maps. In the other direction first Ext can be nonzero.

Each graded complex splits into a complex of multiplicities for each stable type. Indeed nonzero maps of stable bundles of equal slope here are isomorphisms, and the endomorphisms of a stable bundle are scalar. Eliminate isomorphic pairs, using the product-zero condition, and keep the remaining shifted copies separately. The obstruction to deforming this direct sum has the ordinary obstruction of each copy on its diagonal. This follows also by restricting a connection calculation after the indicated change of bases. Thus **every surviving stable type** has zero obstruction in all seven directions.

## Reading the second character

For any surviving type \(D\) the first two characters are killed by all seven lowerings, by contraction of the Atiyah class and the trace formula. In version 2 the same statement follows upstairs by naturality of Hodge variation for restriction and injectivity of ambient cohomology in degrees two and four by weak Lefschetz, as in [the fourfold degree proof](DEGREE.md). In particular the first class is \(rs\theta\), where \(r\) is its rank. The invariant calculation in [the trace proof](TRACE_BOUND.md) and the hyperholomorphicity after subtraction give
\[
             \operatorname{ch}_2(D)= r s^2\theta^2/2+a_D Z,
                       \qquad a_D\ge0 .                              \tag{4}
\]
Indeed the corrected second class is still killed by the seven lowerings, and the automatic lowering excludes a nonzero \(\theta^2\) coefficient. Its curvature energy gives the sign. Vanishing of \(a_D\) is precisely projective flatness. The entire complex has a nonzero \(Z\) coefficient, so at least one surviving type has \(a_D>0\).

On a common multiplication cover clear \(s\) and twist by the correcting line. The resulting bundle is hyperholomorphic and polystable, with first class zero and second class a positive multiple of \(Z\). All stable isotypic factors have equal characters per rank. Indeed the deck group permutes the isotypic components of the pullback of a stable bundle transitively, since an invariant sum descends. Their characters agree by translation. A common twist preserves equality. Thus any such factor gives the promised stable solution, on the marked product itself since the covering map was multiplication. By [the triple bound](TRIPLES.md) its rank is at least four.

[Check 178](receipts/178_polar_levels.json) verifies the Laplacian and filtration degree ranges. A planted higher-to-lower first-order correction cancels a nonzero diagonal error when (3) is lost. The proof requires the splitting into stable blocks at each level for its last step. Extensions inside a single level can change the answer.
