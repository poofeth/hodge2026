# A rational class that agrees under restriction

Let \(S\) be one of the complete local bases in [the correspondence calculation](KIMURA.md). Keep the marked central fiber \(B\). Suppose some element of \(K_0(Y)_{\mathbb Q}\) has **central second character** \(Z\). Then there is a preferred element
\[
             \sigma_S(Z)\in K_0^{(2)}(Y),\qquad
             [2]^*\sigma_S(Z)=16\sigma_S(Z)                           \tag{1}
\]
with that central value. For any local change of base \(S'\to S\) under consideration, the pullback is exactly \(\sigma_{S'}(Z)\). This is equality in rational \(K_0\), including when \(S'\) is a singular intersection. The assertion chooses a lift. It gives no uniqueness among general classes with the two eigenvalues.

## A trace test on tensor words

Use the category from [the preceding note](KIMURA.md), with \(N=h^1(Y)\). On the full subcategory of tensor words in \(N,N^\vee,\mathbf1(1),\mathbf1(-1)\), the ideal of maps realized as zero at the closed point equals the trace radical. Here the radical on \(\operatorname{Hom}(U,V)\) consists of those \(f\) with \(\operatorname{tr}(gf)=0\) for every \(g:V\to U\).

For the first inclusion use the tensor realization, which is injective on scalars. To see the converse, the central polarizations and their inverses are available in the category. On \(N\) use multiplication followed by integration with \(\theta^{15}/15!\), giving a pairing into \(\mathbf1(-1)\). Take \(\theta\) to be the log of a polar line divided by its polar exponent. The inverse tensor on \(H^1(B)\) is the mixed component of the pullback of \(\theta\) by addition, up to a sign. This follows by writing \(\theta=\sum_i u_i\wedge v_i\) in a symplectic basis. Both tensors lift by the given operations and the projector \(\pi_1\) on each \(N\). The two composites with the appropriate sign are the identity modulo the trace radical. The radical is nilpotent on each endomorphism ring by [O'Sullivan, Section 4.2](https://arxiv.org/pdf/0908.0626). Hence the pairing is actually perfect and
\[
                            N^\vee\simeq N(1).
\]

Each word realizes to a single pure weight. Maps between different weights realize as zero. For words of the same weight, take tensor products of the polarizations, choosing the overall signs for the polarized Hodge structures. The adjoint of a realized map \(f\) for the bilinear polarizations is realized by transposing with these pairings. This is also the adjoint for their positive Hodge metrics, since \(f\) respects Hodge types and hence the Weil operators. The supertrace of this adjoint times \(f\) is, up to the one parity sign, the sum of squared absolute values in orthonormal bases. For a nonzero realization this detects it, proving the converse.

Write \(C_S\) for the word category, using formal ordered words and concatenation so the tensor product is strict, and \(\bar C_S\) for its quotient by this ideal. The pseudo-abelian hull of \(C_S\) is Kimura. The quotient also has Kimura hull, by the same symmetric and exterior power identities and closure properties. The quotient has the same objects and its maps are the actual images in central cohomology. Pullback therefore induces a **faithful** tensor functor \(\bar C_S\to\bar C_{S'}\), with the same objects. There may be more maps after restriction.

## Rigidity of the generators

The map on endomorphisms of each individual letter \(C_S\to\bar C_S\) is injective. For Tate lines this follows from the unit. For \(N\), use
\[
 \operatorname{End}(N)\simeq\operatorname{Hom}(\mathbf1,N\otimes N(1))
                \subset K_0^{(1)}(Y\times_S Y)
                \simeq\operatorname{Pic}(Y\times_S Y)_{\mathbb Q}.
\]
The two axes pull any such class back to zero. For example doubling in the first variable acts by 2, while restriction to the zero first variable is unchanged. For a class with zero realization, clear denominators and axis torsion to obtain a line trivial on the axes and of zero central rational first Chern class. The integral cohomology of the central product is torsion free. Hence the central line belongs to \(\operatorname{Pic}^0(B\times B)\), so it is trivial since the axes determine both factors.

For clarity this remains true over every infinitesimal neighborhood of the closed point. In the transition from order \(n\) to \(n+1\) the kernel on Picard groups is
\[
             H^1(B\times B,\mathcal O)\otimes
                              \mathfrak m_S^n/\mathfrak m_S^{n+1}.
\]
Use the exact sequence of units and surjectivity on global units, since the latter are the base units. The two axis restrictions detect all of this kernel by the direct sum formula. Induction gives triviality at every order. Trivializations can be chosen compatibly by the same unit surjectivity. Formal existence over a complete noetherian local base now gives triviality. This proves injectivity, also for the dual letter. This argument uses no rigidity statement for arbitrary codimension-two cycles.

## The choice and the comparison

By [Andre and Kahn as stated in O'Sullivan, Theorem 4.4.6](https://arxiv.org/pdf/0908.0626#page=44), \(C_S\to\bar C_S\) has a tensor right inverse. One can use a strict right inverse on words. Indeed it already fixes objects under the quotient with identical objects. Starting with the identity on the individual letters, identify the tensor product of their images with the image of the word by the structure maps, using the unit map on the empty word. These identifications reduce to the identity. Transport of the functor by them makes it strict by coherence.

There is just one such strict section. More generally, the pullback of a strict section and the new strict section after the faithful inclusion both lift \(\bar C_S\to\bar C_{S'}\). By [O'Sullivan, Theorem 4.4.7](https://arxiv.org/pdf/0908.0626#page=44) there is a tensor isomorphism between the two lifts inducing the identity on the quotient. Its components on the letters must be identities by the preceding injectivity. On concatenations they are identities by strictness. Naturality now says the two choices agree on **every** morphism. This application is to the abstract pretensor categories of Section 4 of that paper. The later construction of motives over a regular base would not by itself apply to our intersections.

Take any class as in the opening hypothesis. Project to Adams weight two and then to \(\pi_4\) in the abelian object. Use the inclusion of this summand into the word \(N^{\otimes4}(2)\) from the projected coproduct divided by \(4!\). We have obtained a map from the unit to that word. Its image in the quotient depends only on \(Z\). Apply the strict section to that image, and use the product into \(h(Y)(2)\) to define (1). The section preserves permutations and their average. Thus its image belongs to the symmetric part, which maps to \(\pi_4\). This proves both eigenvalues. The product and normalized coproduct commute with base change. The comparison of strict sections gives the claimed compatibility.

At the Gaussian center the result is the distinguished central class \(c\) of [the first gluing proof](DESCENT.md). Indeed \(Z\) is a sum of products of symmetric divisor classes there, as in [the Gaussian calculation](GAUSSIAN_PROJECTOR.md). The polarized tensors of those divisors in \(N^{\otimes2}(1)\) are fixed by the section, by the injectivity just proved. Multiplying two such tensors and averaging permutations gives the normalized coproduct tensor of the product, by the primitive formula. Taking the product back therefore gives exactly the products of the original log classes. Equality with \(c\) follows by the distinguished-cycle injection at that smooth fiber.

[Check 255](receipts/255_normalized.json) tests the two axis maps, the signs of the inverse polarization and trace, and the product and coproduct constants on the actual 32-dimensional first cohomology. [The gluing proof](WHOLE_UNION.md) applies this comparison to the full branch union.
