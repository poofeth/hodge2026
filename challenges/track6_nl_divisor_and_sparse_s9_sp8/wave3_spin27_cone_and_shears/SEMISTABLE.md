# The ambient full character cannot stay semistable

Let the abelian sixteenfold vary over the full seven-dimensional polarized spin chart. Suppose there is an analytic bundle family of rank \(r\) with
\[
       c_1=0,\qquad \operatorname{ch}_2=bZ,\qquad
       \operatorname{ch}_4=0,\qquad b\ne0 .                            \tag{1}
\]
Then no member in this open family can be slope semistable for the polarization. Consequently the [rank-17 representatives](INTERLEAVE.md) cannot be chosen with semistable central bundles at arbitrarily high full jet orders, even if the other algebraic K-theory data are relaxed to their fixed cohomological character. Use the [boundedness and approximation argument](CURVE.md) with the semistable open condition.

This concerns the ambient bundle with **zero fourth character**. In particular (1) is a different question from a stable equality case with a free fourth character. It also gives no exclusion of rank-five bundles on the cut fourfold and no divergence estimate for positive maximal slopes.

The [fourth-character test](FOURTH.md) already rules out a single stable bundle of this character. The issue here is that the stable factors of a slope filtration could be singular and have different characters. We use the full period family to control their first two characters and then restrict to a four-torus avoiding their singularities.

## Choosing the period and the factors

Suppose there is a semistable member. Work on a nonempty open set where all are slope semistable, by [openness of slope semistability](https://arxiv.org/pdf/1606.09006#page=16). At a very general point of this set the following facts hold.

1. Rational classes of Hodge type in degrees two and four lie in the spin-invariant spaces. In the marking those spaces are spanned respectively by \(\theta\), and by \(Z,\theta^2\). Indeed remove the countably many proper analytic type loci of rational classes. A remaining type condition holds throughout the period chart. Differentiating it at the original point and using reality gives the seven lowerings and their conjugates as in [the trace proof](TRACE_BOUND.md).
2. The abelian variety is simple. The same countability argument applies to rational endomorphisms. A real endomorphism preserving every graph is given at the center by a complex matrix on the holomorphic part and its conjugate on the other part. It intertwines all seven graph matrices. Taking their pairwise ratios gives the even Clifford algebra on the eight spatial entries. The 64 even products span the whole matrix algebra by [check 123](receipts/123_semistable.json). The endomorphism is therefore the identity there times a color matrix \(U\) satisfying \(UJ=J\bar U\), where \(J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\). Its determinant on the color space is the sum of two complex norm squares. Every nonzero such matrix is invertible. A proper abelian subvariety would give a nontrivial rational projector using its polarization complement.

At such a point take a filtration of the bundle by saturated subsheaves with stable torsion-free slope-zero factors \(F_i\), and put \(G_i=F_i^{**}\), of ranks \(r_i\). These are stable reflexive sheaves. Intersecting a subsheaf with \(F_i\) preserves its degree, so stability passes to the hull. All their first Chern classes vanish rationally by fact 1 and the zero slopes.

Transport the original flat hyperkahler metric and quaternionic structure by an element of the real spin group giving this period. The polarized form is preserved. This is a construction on the vector space, so it gives translation-invariant structures on the quotient by any lattice. The class \(Z\) remains quaternionically invariant. Denote the original complex structure at this transported point by \(I\) and an orthogonal induced structure by \(J'\). Use degree on four-classes against the fourteenth power of the respective Kahler form.

We have
\[
                 -bZ=\sum_i c_2(G_i)+\sum_i [W_i] ,
\]
where \(W_i\) are the effective codimension-two parts of \(G_i/F_i\), with lengths. On every term the \(I\)-degree is at least the \(J'\)-degree. For the hulls this is [Verbitsky, Corollary 3.24](https://arxiv.org/pdf/alg-geom/9712012#page=33), using \(c_1=0\). For the effective cycles it is the Wirtinger inequality, [Proposition 2.11 there](https://arxiv.org/pdf/alg-geom/9712012). The left side has equal degrees, so each hull has a hyperholomorphic connection. Every cycle component attaining equality is trianalytic. The singular set of each hull is also trianalytic by [Claim 3.16](https://arxiv.org/pdf/alg-geom/9712012#page=31).

On a simple flat torus every proper trianalytic subvariety is finite. On its smooth part the second fundamental form is complex linear in either argument for both \(I,J'\), by symmetry and parallelness of the structures. Applying them in different arguments gives both \(IJ'\) and \(J'I\) on its values, hence zero. The tangent plane is locally constant. A positive-dimensional component thus contains an open part of a translate of a complex linear space. The entire translate lies in it by analytic continuation. Translating by small vectors of that space gives overlapping open subsets and preserves the irreducible component. Its stabilizer is a closed complex subgroup of the torus, of positive dimension, contradicting simplicity. Equivalently the stabilizer is the fiber over the component under the translation map to the Hilbert scheme.

It follows that the \(W_i\) vanish, the singular sets are finite and \(G_i/F_i\) has codimension at least three. By fact 1 and quaternionic invariance,
\[
             \operatorname{ch}_2(G_i)=a_i Z,\qquad \sum_i a_i=b .
\]
Here quaternionic invariance excludes the extra \(\theta^2\) by \(N_I\) in the original graph notation. The invariant first two Chern classes for a reflexive hyperholomorphic sheaf follow also from [Verbitsky, Proposition 3.17 and Theorem 3.19](https://arxiv.org/pdf/alg-geom/9712012#page=31).

## Moving the data to a rational spin point

We need the conclusions just obtained at a point where rational quaternionic subtori exist. We explain the passage because a very general period has no such subtori.

Flag, hull and injection data with the stated properties are parametrized by countably many finite dimensional analytic spaces over the period domain, with locally closed strata. One construction uses relative flag Quot schemes of the bundle, further Quot schemes of sums of negative polar lines for \(G_i\), and the relative morphism spaces for \(F_i\to G_i\). There are only countably many polynomials and presentations. Locally use the algebraic moduli chart of polarized abelian varieties with level and a presentation of the original bundle as a quotient by evaluation after a high twist. This realizes the parameter spaces by analytic pullback of algebraic spaces of finite type. For the needed bundle families coming from [approximation](CURVE.md), the relative Quot chart is already given. Flatness, injectivity and the dimension condition on the cokernel can be imposed by stratification. Local freeness off a finite set is a fiber dimension test on a Fitting locus. For reflexivity one can equivalently exhibit \(G_i\) as the kernel of a map between two sums of polar lines, by dualizing a presentation of \(G_i^\vee\). Such kernels are reflexive by the depth criterion. Exactness on fibers is imposed on strata by flattening the images and cokernels. Stable sheaves are selected by openness. Their Chern characters are locally constant in the marking on a smooth stratum, by a locally free resolution of each flat family. Retain the conditions on the first two characters above.

These spaces cover the very general points just considered. Stratify further into countably many smooth pieces on which the period map has constant rank, using the rank minors and induction on dimension. If no piece had full rank their images would have measure zero, by the constant rank theorem and countable charts. Thus the required data exist over a nonempty analytic open set of periods.

Rational spin transports are dense locally. In the holomorphic and conjugate splitting take the real infinitesimal operators \(N_{g_j}+\overline{N_{g_j}}\) and \(i(N_{g_j}-\overline{N_{g_j}})\). The blocks of a lowering into the conjugate part are, up to sign, \(g_j\epsilon\), symmetric involutions. The real operators are rational on the marked real coordinates and square to one. For either operator \(M\) the element
\[
                (1+sM)(1-sM)^{-1}
                   =\frac{1+s^2}{1-s^2}I+\frac{2s}{1-s^2}M
\]
is on its one-parameter subgroup for real \(|s|<1\). Products for the fourteen operators give local coordinates at the starting point by their independent period derivatives. Rational values give the required density, also on the connected orbit by taking successive such products. Choose one in the open set. The stable reflexive \(G_i\) there are again hyperholomorphic by their first two Chern classes. Their singularities are finite by the retained condition. All the indicated structures now come from the original marked Gaussian ones by rational linear transport.

## Restricting without losing a fourth character

Remove the finite singular sets of the \(G_i\). On the resulting open set the original bundle has a filtration by bundles with quotients \(G_i\). In detail this first holds after also removing the supports of \(G_i/F_i\). Those supports have codimension at least three, so an extension of two bundles already defined across them extends uniquely as an extension class. Indeed restriction is an isomorphism on \(H^1\) of their Hom bundle by vanishing of local cohomology below codimension. Apply this inductively. The recovered total bundle agrees with the original by extension of its isomorphism and inverse across codimension at least two. Thus there is no hidden fourth-character correction from these supports.

Use the quaternionic subtorus \(T\) with complex indices \(0,1,8,9\) in the transported frame. It is rational by the preceding choice. Its general translates avoid the finite singular sets. Cohomology calculations use the transported forms, independently of the covolume of its lattice. A hyperholomorphic connection restricts to a hyperholomorphic unitary connection on these translates. In particular the restriction of each \(G=G_i\) is polystable of slope zero. We need a little more, since a priori the traces of different summands on a translate might differ.

**Claim.** On a general translate, every stable summand of \(G|_T\) has second character divided by rank equal to \((a_i/r_i)Z|_T\).

Let \(\pi\) be the quotient onto the torus with fibers these translates. Work over a dense open set of the base avoiding the bad fibers and where \(\pi_*\mathcal End(G)\) is a vector bundle commuting with base change in degree zero. This follows from cohomology and base change. Each fiber algebra is a product of full matrix algebras by polystability. Its center is the kernel of the commutator map to the Hom bundle. Shrink once more to constant rank of this kernel. Locally the primitive central idempotents vary holomorphically. In the center the derivative of \(e^2-e\) is multiplication by the invertible \(2e-1\). The local idempotents remain orthogonal and sum to one by uniqueness near the given ones.

On evaluation these give holomorphic projectors on \(G\) over an open set of the total torus. They are self-adjoint, since on every fiber they are the isotypic projectors of the unitary polystable connection. A holomorphic self-adjoint projector is parallel in all directions by compatibility of the Chern connection with adjoint. Thus parallel transport permutes these finitely many projectors. This holds on the whole smooth locus of \(G\). Indeed loops there can be approximated by loops avoiding the excluded analytic subsets, and preservation of the unordered set of projectors is closed under limits of transports.

The permutation action is constant under based homotopy, by continuity and discreteness. It is transitive, since the sum over any orbit gives a global parallel projector on the smooth locus. This extends as an endomorphism of the reflexive sheaf, which is simple by stability. Kill the finite permutation action by a finite cover. Removing finitely many points in this dimension does not affect the fundamental group, so the cover is induced by an isogeny of tori. On it the parallel subbundles are permuted transitively by deck translations. Their Chern classes through degree four are equal. Indeed these cohomology groups on the complement of the finite set identify by restriction with those on the covering torus, and translations act trivially there. The same holds for the ranks. Restrict back to a good fiber, using injectivity under finite pullback. Each isotypic block is a sum of identical stable bundles. This proves the claim.

## The sign on the four-torus

For any one stable summand \(W\) on \(T\) let \(q\) be its rank and \(\operatorname{ch}_2(W)=a Z|_T\). Use the harmonic algebra of [the trace calculation](TRACE_BOUND.md) on this smooth fourfold. The translation indices in this paragraph are tangent to \(T\). Put \(x=z_1z_9\) in the original numbering and \(x_0=x-\operatorname{tr}(x)1/q\). Stability implies that the harmonic representative of \(x_0\) is primitive, since \(\Lambda\) takes it to a degree-zero endomorphism with zero trace. Hence
\[
 0\le -\nu_2(x_0 x_0^\natural)
       = -\nu_2(x x^\natural)
            +\frac1q[\operatorname{tr}(x)\operatorname{tr}(x^\natural)]_{\rm top}.
\]
As in [the fourth-character proof](FOURTH.md), quaternionic conjugation on a pair of translation indices has the two individual signs. The trace word for \(x x^\natural\) has order \(1,9,0,8\), an odd permutation of \(0,1,8,9\). Thus the first term on the right is the coefficient of \(\operatorname{ch}_4(W)\) in the ordered \(p\)'s followed by the ordered \(q\)'s on this torus. Denote this coefficient by \(c(W)\). The traces of \(x,x^\natural\) are \(4a q_0 q_8,4a q_1 q_9\) by direct expansion of \(Z\). Their product has coefficient \(-16a^2\). Thus
\[
                             c(W)\ge16a^2/q .
\]
[Check 123](receipts/123_semistable.json) rebuilds this restriction from \(E,F,L\) and the one Clifford axis acting inside the plane. The other six take the plane out of itself. It also computes the coefficient 96 for \(Z^2/2\) in the same frame.

Add over all the stable summands of the restrictions and use the claim. The fourth character of the total bundle has coefficient at least
\[
                         16\sum_i a_i^2/r_i\ \ge\ 16b^2/r>0 .
\]
This contradicts (1). The proof uses the existence of an open set of seven-parameter semistable deformations. It does not assert this conclusion for a single semistable bundle at the Gaussian point.
