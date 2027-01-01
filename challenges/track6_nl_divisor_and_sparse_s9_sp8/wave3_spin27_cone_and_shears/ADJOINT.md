# A coupled presentation with scalar endomorphisms

There is a finite presentation on the marked Gaussian torus with the following properties together.

* The vertices are hyperholomorphic lines with multiplicities. Its first character vanishes. The normalized character is a polynomial in \(Z\), with a strictly positive coefficient on \(Z\). The [fourth ratio](FOURTH.md) can be made arbitrarily close to \(0.7657493355916684\ldots\), the value in [the flow calculation](FLOW.md).
* Its degree-one matrix \(b\) satisfies \(b^2=-o_A\) in the actual Ext algebra, for the nonzero direction \(A\) of [the integral construction](INTEGRAL.md). This includes the mixed products between the original arrows and the arrows joining the summands.
* Every coefficient endomorphism is scalar. In particular there is no invariant direct sum decomposition. There **is** a nonzero proper invariant family. This last fact prevents use of the stable return.

This uses the 21 centered columns with a modified finite correction. Only finitely many systems are used in each example. As in [the common inverse](COMMON.md), the argument chooses parameters in open sets by limits and then solves for positive rational ranks exactly.

## Two irreducible inputs with full coefficient Lie algebra

Use split line systems, rigidified as in [the Lie calculation](LIE.md). The first input is the rank \(r=290000\) system there with normalized character \(\chi\) and \(a=5/11\). Its coefficient Lie algebra, including the traceless diagonal slope operators, is \(\mathfrak{sl}_r\).

For a second input we need \(a>7/5\) and the same Lie algebra conclusion at its own rank. Here are the extra details for a common inverse of many factors. Take independent copies of the first input at slightly different scales, with total variance coefficient near one. Shift by \(tQ\) near \(t=7\), invert, and center. At the Gaussian limit the resulting \(a\) is
\[
                         1.798099814644847\ldots
\]
by [the rational calculation](receipts/78_adjoint.json). Indeed insert the limiting character at \(a=5/11,w=1\) in (1) of [the profiles](PROFILES.md). The argument giving actual finite inputs with the strict inequality and a common equation direction is [the regular return construction](RETURN.md). We can require the following generic conditions as well.

1. Before the inverse the slope tuples are distinct, span all 36 coordinates, and are asymmetric under negation. These follow from varying the scales independently and the corresponding properties of one factor. After the inverse and centering these open algebraic conditions still hold generically. To see this, take \(t\) large. The centered slopes, multiplied by \(t^2\), tend to \(-QSQ\), with the original weighted mean zero.
2. There is an isolated ordered difference after the inverse. Choose the step 22 to 70 in one factor, with corner 41 in every other factor. Put \(u=(0,-2,-5,-3,1,-1,6,0)^t\) in site order. The first difference, taking 22 minus 70, is \(-5uu^t/36\). Among the 2,304 matrices the value \(S_{41}Q u\) occurs just once. [Verifier 78](verify_78_adjoint.py) checks the direction and uniqueness modulo 1009, using the site order for \(Q\) too. All denominators are units by [46](receipts/46_integral.json). The exact rank-one direction also follows by substitution at the two indicated corners.

   Indeed expand \((S+tQ)^{-1}\) at infinity. The order \(t^{-2}\) coefficient of a coinciding difference forces the same step in the first factor and no changes in any other factor, by varying the scales and using isolation in the first factor. The next coefficient uses \(QSQSQ\). For a spectator difference \(D\) it forces
   \[
                         DQu\,u^t+u\,u^t QD=0 .
   \]
   Thus \(DQu=0\) and the spectator has to be 41. Centering cancels in differences. This proves generic isolation since the list is finite.

All choices can be made in the required open neighborhood with rational square scales and rational shift. Splitting and taking the irreducible subsystem preserve the slope probabilities and the occurrence of the step. For the latter, its vanishing on the subsystem would imply vanishing on all its deck translates, which span. Thus the three hypotheses of the Lie calculation hold. Both inputs have six-direction invariant characters. On either one, changing the flat translation and applying any of the required color rotations preserves these assertions.

## Substituting traceless endomorphisms in the columns

For any chosen input \(D\) of rank \(s\) write \(G(D)=\operatorname{End}_0(D)\) for the traceless endomorphism bundle, with the induced adjoint arrows. It is a direct summand of \(D\otimes D^\vee\) and has dimension \(s^2-1\). The arrows have the required curved square by the tensor sign and duality. Its coefficient system is irreducible by the action of \(\mathfrak{sl}_s\) on itself. In detail, the slope torus acts by differences of slopes, and every aggregated nonzero-ratio coefficient acts by the induced commutator. An invariant subspace would be an ideal. The nonloop arrows suffice together with the vertex projectors. This reasoning permits many copies of the trivial line inside \(G(D)\).

Several such adjoint factors in a product can have independent coefficient algebras. Make independent generic translations of the underlying \(D\)'s. No ratio line supporting a nonzero step in one factor then agrees with a step ratio from a different factor. This uses only that the translation map to the flat line group for a nonzero slope change is nonconstant. Summing the blocks for each ratio recovers the individual aggregated coefficients with identities on the other factors. They generate the full Lie algebra on that factor even without its individual slope torus. In fact the Lie algebra generated by the nonzero-ratio coefficients of \(D\) is an ideal of the full algebra, since each generator is a weight vector for the slope torus. It is nonzero, hence all of \(\mathfrak{sl}_s\). This proves irreducibility of the product.

If \(D\) has centered normalized character \(Y\), the normalized character of the adjoint is
\[
         1+\frac{s^2}{s^2-1}\big(Y Y^\vee-1\big).
\]
It is even. The second character is multiplied by \(2s^2/(s^2-1)\), leaving \(a\) unchanged. Thus products of scaled copies of these two adjoint inputs have the same 21 Gaussian limits as before, by the truncated logarithm.

For the correction in degree eight use three low adjoints. Put \(c=r^2/(r^2-1)\). Before slope rescaling the extra coefficient \(\ell\) of [the balance calculation](BALANCE.md) is
\[
 \ell(G_8)=-17408c/5887,\qquad
 \ell((G^3)_8)=3(-17408c-39936c^2)/5887,\qquad
 \ell((G(gG)(g^2G))_8)=3(-17408c+19968c^2)/5887.
\]
Here \(G\) in the character formulas denotes the normalized character, and \(g\) is the cyclic color change of that calculation. The first equality uses \(c(2\ell(\chi_8)+\ell(\chi_4^2))\). In a mixed product of degree-four terms the only contribution after removing polynomial terms uses \(2c\chi_4\) from each. Thus the two triple signs are strictly opposite. Small independent changes of the scales keep the signs.

## Adding the proper prefixes

Fix one of these approximating products with a triple appended, putting a low adjoint first in the ordering. Call the number of factors \(n\). Include every prefix of lengths \(1,\ldots,n-1\) in a small positive rational proportion, say \(d\) each by rank. Also include the empty product of rank one in proportion \(d/(2(r^2-1))\). Assign the remaining proportion to length \(n\). The empty products will share a multiplicity space. In particular there will be twice as many actual length-one products as empty copies.

Average each such list over the color quadrature of [29](receipts/29_cubature.json). Each prefix still has six-direction invariance, with vanishing odd terms. For sufficiently small \(d>0\) the two signs persist for each column. Cancel \(\ell\) using the actual rational values on the two choices of triple. Solve again for the positive ranks by [the rank-20 calculation](COMMON.md). Choose the approximations sufficiently close and \(d\) sufficiently small for the open conditions there and for the fourth ratio. A small common square rescaling can make all the final inverses regular, including on the prefixes, before the rational solves. The usual common units and clearing of denominators give integer numbers of copies in every list. In the input before inversion the total rank of each designated length is its specified fraction. One can multiply everything by a further common integer.

Use a finite rooted tree with a node for every nonempty product copy. Every copy of a given length greater than one takes one parent from among the corresponding copies of the preceding length of that same list. In making it, reuse the parent's translated factors and append a freshly translated last factor. There is no upper or lower bound on the number of children of the same parent. All length-one nodes are attached to the empty space \(W\). Write \(m=\dim W\), so that their number is \(2m\).

The nonempty nodes are pairwise nonisomorphic as coefficient systems, and can be kept so even up to any of a prescribed finite list of translations of the entire base torus. Indeed for two nodes choose a factor occurring in just one of their paths. Some line in its product uses a nonzero slope in that factor. Its flat part varies nontrivially with that factor's independent translation. The other node has only finitely many lines independent of this variable. Avoiding the corresponding coincidences is open dense. The same applies with a fixed common slope twist on all the products. None of these nodes is isomorphic to an empty line. This argument does not require slopes in the whole product to be distinct.

## The joining arrows

Let \(b_0\) be the original block diagonal curved matrix. For an added factor \(G(D)\) take one nonzero translation class
\[
            z_v\in \operatorname{Ext}^1(\mathcal O,G(D)).
\]
This is the normalized Atiyah evaluation on \(D\), regarded as an endomorphism-valued one-form. Its trace vanishes by centering. A nonzero evaluation exists by the nonzero slopes. It is supported on the trivial line inside the endomorphisms, in the sense that its entries are scalar one-forms on diagonal blocks. The reverse map from \(G(D)\) to \(\mathcal O\) sends \(T\) to \(\operatorname{tr}(z_v T)\). It too is nonzero, by the perfect trace pairing on traceless matrices.

Orient every edge from even length to odd length. Use the forward or reverse class as necessary with identities on the common factors. At the root use nonzero rows on \(W\), taking the first \(m\) rows to be the coordinate rows and one further row their sum. Write \(c_0\) for the resulting matrix. We have
\[
                    c_0^2=0,\qquad b_0c_0+c_0b_0=0 .
\]
The first is by the orientation. For the second, the differential on maps from the unit to \(\operatorname{End}(D)\) is the graded commutator with the original degree-one class on \(D\). It kills \(z_v\) by centrality of Atiyah evaluation. Equivalently across a line step the difference of evaluations belongs to the two-dimensional surface space. Its product with that step vanishes on the surface by the index-one calculation. The trace pairing is equivariant, giving the same assertion on the reverse map. The unchanged factors give cancelling products by the tensor sign. Hence **all** the squares hold for \(b=b_0+c_0\).

Every endomorphism commuting with the coefficients must commute with \(b_0\) separately. Its entries preserve line type, \(b_0\) changes slopes and \(c_0\) preserves them. By irreducibility and the chosen translations the endomorphism is scalar at every nonempty node and a matrix on \(W\). Each prescribed row is a left eigenvector of that matrix. The coordinate rows and the sum force a common scalar. The other arrows then propagate it throughout the tree.

[Verifier 79](verify_79_tree.py) checks this mechanism on five independent elliptic surfaces, using adjoints of opposite pairs, four branches and one common factor. It tests the whole commutant, including the collisions at the trivial line. The invariant sink has dimension 12 in dimension 23. All eight nonzero mixed products with the common factor cancel. Using a scalar one-form from the wrong factor, changing an internal sign or losing a connecting row each fails its respective test.

## Retaining scalar endomorphisms through the common inverse

First shift by the prescribed multiple of \(Q\) and apply the full Fourier equivalence. By [the inverse calculation](RETURN.md) all bundles are in one shift, the square transports, and the coefficient endomorphisms are preserved. The final centering twist may require a multiplication cover. We supply the extra argument here because irreducibility cannot be assumed in the descent argument.

Fix the finite cover large enough to split the transformed lines and implement the final twist. Its size can be fixed using only the slopes. The endomorphism algebra of the pulled back arrow system decomposes by deck characters. Its piece for a character is the space of intertwiners from the system to its twist by the corresponding torsion line, by the projection formula and the character decomposition of the direct image of the structure sheaf. The condition on arrow classes respects this decomposition, by the same projection formula on Ext. By Fourier equivalence the latter twists correspond to translations on the source. Include all those translations in the preceding generic choice.

For each translation every nonzero intertwiner is invertible. Indeed it must still intertwine the nonloop parts separately. It therefore pairs each nonempty node only to its own translate, by an isomorphism or by zero. At the root it is zero or a matrix times a line identification. If zero there, every singleton intertwiner vanishes by its edge equation. If a singleton intertwiner is zero, its row kills the root matrix. Otherwise the edge equation forces its row times the matrix to be a multiple of that row, since the tensor of the row with a nonzero arrow maps to the corresponding tensor. Hence in all cases the matrix is scalar by the same row test. A nonzero scalar forces every singleton intertwiner to be invertible. Along any remaining edge, invertibility on one side forces invertibility on the other by the nonzero arrow and the zero-or-isomorphism alternative. Vanishing propagates in the same way.

Thus every nonzero deck piece has dimension one, with an invertible generator. Their degrees form a subgroup. The algebra is a twisted group algebra of this finite subgroup, hence semisimple. For example, average a vector space projection to a submodule over conjugation by the generators to obtain a module projection. The deck group permutes the simple matrix blocks transitively, since a union of orbits would otherwise give a nonscalar invariant central projector. In each block the primitive idempotents give isomorphic arrow summands. It follows that **any one primitive summand** has scalar endomorphisms and the same normalized character as the full pullback. Indeed the summands are isomorphic up to deck translations, which act trivially on cohomology. The common line twist to center the result is made after selection and leaves the endomorphisms unchanged.

The odd-length invariant part survives this selection. The intertwiners above preserve the node splitting, so each primitive idempotent preserves that part. All primitive summands have the same fraction in it by the isomorphisms and deck translations. The fraction lies strictly between zero and one. Hence the system is indecomposable with a proper invariant family.

## Test of the missing direction on this coupling

There is also a direct reason that an infinitesimal correction to these arrows alone is insufficient. Choose a path of length two. On all descendants, including this node, put the two translation matrices of its first two factors \(S_1,S_2\), using zero off the corresponding subtrees for a factor that is absent. Their associated degree-one forms are closed for the arrow differential. For the internal arrows this is the ordinary centrality on each factor. A joining arrow either identifies that factor unchanged or adds or removes it at a zero-slope entry. In particular \(F(\{S_1,S_2\})\) is closed.

The missing obstruction in the source chart is \(F(I-S^2)\) for the total \(S\). Pair it with this closed class by the cyclic degree-four trace. On each node containing both factors the only surviving term of the expectation is minus the self-pairing of \(F(\{S_1,S_2\})\), since the factors are independent and centered. In the sign convention of [the two-class calculation](AXIAL.md) its magnitude per unit rank is
\[
                    w_1w_2(21504-224(a_1-3)(a_2-3))>0.
\]
Every contributing node has the same sign. Thus the missing obstruction is not an arrow commutator. The class being tested is exactly the pullback of the last obstruction by the Fourier congruence, up to common scale. Its nonexactness also persists on pullback, by averaging over the deck group, and on primitive summands, by the isomorphism and translation argument above. This rules out a first-order continuation in that direction at this presentation. It leaves open changing the joining arrows so that the separate factor evaluations cease to be closed.
