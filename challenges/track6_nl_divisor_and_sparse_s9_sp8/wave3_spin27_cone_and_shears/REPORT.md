# The trace bound and the seven period directions

The target \((2,-7,21,0)\) is an exposed ray. For every finite irreducible square-zero system in the question, the linear functional
\[
             \ell=7\tau_0+2\tau_1+\tau_3
\]
is nonnegative. Its zero set consists precisely of systems with **unaveraged** \(\operatorname{ch}_2=aZ,\ a\ge 0\). A positive mixture of rays that miss \(Z\) cannot reach it. This answers the trace-bound alternative. I have not constructed a nonflat irreducible equality case or proved it impossible.

There are three different measurements of progress.

| Question | Result | Evidence |
| --- | --- | --- |
| How close can a finite example get by the Wave 2 squared projection? | Above **99.897973399 percent**, starting from \(1029/1168\) in Wave 2 | [Finite powers](INTEGRAL.md), [exact intervals](receipts/45_finite.json) |
| How many spin-period directions lift simultaneously for the stable example before averaging? | **Six of seven**. The seventh fails already on the second character. | [Regular transform](ROTATION.md), [stable return](RETURN.md) |
| Can one fixed nodal determinant on a fourfold have compatible first-order motions in all seven directions? | **Yes**. One choice agrees through degree thirteen on seven analytic hyperplane families. The original center is singular for a separate reason. A full seven-parameter family remains open. | [Normal sections](JETS.md), [compatible classes](TOWER.md) |

For the [rank-five follow-up](STEERING_DIRECTIVE.md) Sections 16 through 18 give [a quantitative test](LINEAR_COST.md) and [a compatible integral tower](WHOLE_TOWER.md) on the entire intersections of the seven thickened branches. If the central maximal slope grows more slowly than the fourth root of \(\log h\) along a subsequence of the joined orders, the seven-variable ordinary class follows. For the new choice of tower this would recover the exact integral classes over every joined base after one fixed multiplier. It now suffices to use [rank two off any curve](OPEN_RATE.md). Unconditional boundedness or divergence for all lifts remains open.

For a three-term monad with both outer lines nonsplit at opposite twists \(-p,p\), the square-root lower bound for the maximal slope is [sharp even on the whole fourfold](FIVE_SHARP.md) with the exact integral rank-five class. The monad product vanishes on the full joined base. The [regularity bound](QUADRATIC_REGULARITY.md) for all such representatives is quadratic in the maximal slope, also with sharp exponent.

A broader test uses [the second-character defect](DEFECT_RETURN.md) of the middle term. It allows arbitrarily large individual slopes and an unbounded polar coefficient. On the fourfold, defect growing more slowly than \(\sqrt{\log h}\) at fixed rank would suffice. I have not obtained such a sequence.

The first number measures a squared angle between averaged characters. It counts neither lifted dimensions nor a fraction of an algebraic class.

## 1. Exact inequalities

Assume the stable hyperholomorphic summands are pairwise nonisomorphic, the multiplicity spaces are finite, \(c_1=0\), and the matrices of all the Ext coefficients have no common proper nonzero subrepresentation. Matrix loops are allowed. Put \(t=\tau_0,\ u=\tau_1,\ v=\tau_3\). Then
\[
 \boxed{\begin{gathered}
       \tau_2=7t-u-v,\\
       v\ge0,\qquad 7t+2u-v\ge0,\qquad 35t-8u-5v\ge0 .
 \end{gathered}}
\]
Here \(t\) is proportional to curvature energy. For \(t>0\) the normalized allowed triangle has rays
\[
                (2,-7,21,0),\quad (8,35,21,0),\quad (1,0,0,7).
\]
This is the **exact region for all mixed degree-two metric tests**. The [two-plane calculation](TRIANGLE.md) and the [upper corner](UPPER_CORNER.md) prove necessity and sharpness for those tests. They leave open which points are attained by finite quivers. In particular those tests alone cannot give a strict universal numerical gap from the first corner.

The stronger equality statement uses the actual arrow system. Balance \(b\) by minimizing its norm over changes of multiplicity bases. Write \(b^\natural\) for quaternionic conjugation on the form indices with adjoint on the coefficients, \(d=[b,-]\), \(d'=[b^\natural,-]\) in the graded Ext algebra, and \(o_j\) for the seven Chern-normalized Atiyah obstructions. The minimum and \(b^2=0\) give \(dd'+d'd=0\). Solve \(\Lambda dd'h_j=\Lambda o_j\) on traceless degree-zero endomorphisms. Then
\[
                  8\ell=\sum_{j=0}^6\|o_j-dd'h_j\|^2 .
\]
Irreducibility makes the kernel of this linear solve exactly the scalars before trace removal. At equality every obstruction is exact. Inserting each into the trace identities kills **all** lowerings of the entire character. The two degree-four spin invariants are \(Z,L^2\). The automatic lowering kills \(Z\) and excludes \(L^2\). Conversely \(\tau(Z)=24(2,-7,21,0)\) gives zero. See the [proof including the normalization](TRACE_BOUND.md) and [integer checks](receipts/01_trace.json).

This applies to every finite rank-two-step system under the hypotheses and also to higher-rank stable vertices. It excludes a repair using positive translated tensors of off-target systems, even with different supports. A system on a proper common quaternionic subspace cannot itself give nonzero equality, since contracting \(Z\) in its holomorphic indices gives a full-rank form. For reducible arrows the bound applies to
\[
               \operatorname{ch}_2(D)-\sum_s c_1(D_s)^2/(2r_s)
\]
with \(s\) running over simple coefficient factors of ranks \(r_s\). The correction matters. Two opposite grade-one lines with zero arrows violate the uncorrected bound even though their total first character vanishes.

## 2. What the two escape tests decide

**A single period ray.** For a direction \(z\) whose seven entries are rationally independent in the marked basis and \(z\cdot z\ne0\), solving \(b^2=-o_{g(z)}\) gives solutions for independent parameters on the same multiplicity spaces, after passing to the direct sum of simple factors if necessary. The [proof](DIRECTIONS.md) first obtains horizontality from rationality, reality and a Clifford bracket. The norm argument then solves the higher corrections in the image of \(d'\). The allowed edges need only the original ones and their conjugates.

The [mixed-length check](receipts/04_mixed.json) recovers the 107 labels from Wave 2. Their residual \(\operatorname{diag}(64,0,64,64,64)\) vanishes on the chosen active tuple and has nonzero first derivative \(128x\) in one independent direction. Changing labels would require a further argument. The [incidence proof](CONORMAL.md) excludes all multiplicities in the primitive loopless conormal model, also with scalar loops. It does not exclude unrestricted matrix loops on arbitrary new supports.

**Symplectic Lagrangian planes.** The relaxed linear return equations have positive integer multiplicities of sum 30 already at Gram determinant at most four. For the saturated pair and triangle rules of the Wave 2 lattice, no closed family exists at any height. The [parity proof](LAGRANGIAN.md) uses the parity of the three primitive rays modulo two. The [census](receipts/05_lagrangian.json) finds 636 planes, 4,840 edges and 16 matching corners through determinant 36. The unlimited-height conclusion comes from the proof. In the eight-dimensional symmetric chart the whole covariance would have to span all 36 symmetric axes. Balanced reflections in half-dimensional Lagrangians are traceless and fail that requirement.

## 3. The finite construction

A first [256-vertex cube](CUBE.md) has all centered slopes of quaternionic rank eight and all 1,024 steps of complex rank two. Its projection is \(83167/87104\). The stronger example uses two rank-448 inputs, a regular graph transform, a symmetric power and a second inverse.

1. Use the [three-parameter pencil](receipts/23_pencil.json) at the integral specialization of [the first kernel](INTEGRAL.md). All 2,304 corners are regular. The rank entering the symmetric power is 290,000 with gcd one among the component ranks. The isolated directed difference from index 22 to 70 and the rank-36 span give the [Lie algebra test](LIE.md) for irreducibility of the symmetric power.
2. Take power \(9\,280\,000\) and add \((38\,480\,111/1009)Q\) in the stated units. Reduction modulo 1009 ensures every monomial is regular for the inverse. The [finite character calculation](SYMMETRIC_POWER.md) keeps 16 partition terms exactly and bounds the other 51 using the exterior Gram matrices. The resulting normalized second character, up to choice of scale, is
\[
           w\big(Z+(a-3)h_Q^2/2\big),\quad w>0,\qquad
           1.79847975425752<a<1.79848444662086.
\]
3. The [rational graph and isogeny](RETURN.md) return a stable hyperholomorphic factor on the marked fiber. The intermediate square is curved. Stability and the zero first character on return give the six horizontal motions by primitivity. The seventh fails since \(a\ne3\). In the Wave 2 metric the squared projection after the color average is
\[
       \frac{4(a+17)^2}{5((a+6)^2+14(a+6)+113)} .
\]
The [finite lower endpoint](receipts/45_finite.json) exceeds \(0.99897973399\). The [integral input check](receipts/46_integral.json) ties this interval to the rank actually used. The bound is for an actual finite construction. There is no claim that it is optimal.

For genuine nonzero square-zero arrows tensor a sufficiently large scalar pullback factor with opposite surface lines and use two nonzero Serre-orthogonal arrows. The strict projection threshold persists under this small relative change. The last section of [the return proof](RETURN.md) gives the translated tensor construction for the average. The six simultaneous directions above refer to the unperturbed stable bundle before averaging.

There is a separate [six-dimensional family with the exact target](SIX.md). It uses a perfect complex and 14 opposite line pairs. Its central rank is \(124\,554\,051\,612\) and its second character is \(11\,811\,160\,064 Z\). At singular corners the 864 rank-seven adjugates are essential. The line projectors persist and their determinants obstruct the seventh direction. The [positive character correction](BALANCE.md) also gives a polystable realization up to normalization on this six-plane. Both results depend on keeping summands that can move together in six parameters.

## 4. Matrix kernels and periodic closures

The [positive flag law](FLAGS.md) solves every traced return at all nine levels. The [matrix construction](ARROWS.md) also meets the diagonal equations and has irreducible coefficients. Mixed products are a separate condition. The obstruction below uses them and is specific to the indicated graph.

For the 86 orbits of `Wave 2r`, merge edges lying in a common simple four-cycle, taking the transitive closure. Two consecutive edges in different classes have a unique middle subspace. The product of their matrices must vanish for each pair of labels. The independent label spaces for different intermediate flat types follow from the character decomposition of a finite isogeny. Reordering intervening matrix loops reduces their commutators to shorter words and opposite-edge products. Induction shows the same vanishing with **any** string of intervening loops. Thus an irreducible system uses only one class of edges.

The [exact graph check](receipts/103_turns.json) finds 321,025 such classes in 962,304 edges on 668,036 vertices. Only one touches more than eight vertices. It has 6,020 vertices and 23,808 edges. See the [matrix proof](TURNS.md).

A further [local calculation at the critical inverse](POLES.md) excludes nonzero equality on **any sublist** of these 86 orbits. It assumes positive transformed mass and the specified critical inverse of an irreducible square-zero input. A rank-seven pole would need at least five suitable regular neighbors. The [two surviving pole types](receipts/104_poles.json) can offer at most three and two. This permits arbitrary matrices, multiplicities and loops. The result leaves other graphs and transforms open.

There is a stronger test for new supports in the same critical reflection model. [Local orthogonality](CLUSTERS.md) separates groups of neighbors even inside a globally connected square component. Connect regular vertices only through squares with two regular vertices. In **each** resulting component, the [opposite edge returns](INCIDENCE.md) force an isotropic fourth moment of both sets of pole directions, with at least eleven directions on either side. Each component must have [at least 138 distinct regular matrices](REGULAR_SQUARES.md). [Check 119](receipts/119_incidence.json) gives the moment calculation and [check 120](receipts/120_squares.json) gives the counting tests. The proof leaves larger supports open.

On the [21-branch construction](BRANCHES.md) an additional actual step can make the coefficients irreducible, but it violates a mixed square equation. Periodicity of labels does not give periodicity of slopes. Only 7,411,887 of 43,046,721 indices in the [nine-level test](PERIODIC.md) have the right rank, and the minimum terminal index precludes any full permutation. The [separation argument](SEPARATION.md) and [local deformation calculation](NEIGHBORHOOD.md) show that sufficiently small square-zero perturbations of the indicated generic choices remain reducible. This is local to the chosen summands, labels and frames.

## 5. One fixed nodal determinant

The [split example](SIX_SLICES.md) has [zero tangent image](TANGENT.md) despite the existence of ramified motions on the hyperplanes. I changed the central bundle. The new fixed example is an existence result, with no numerical upper bound on the polar twists or the common integer \(b\).

Let \(A=\mathbb C[[t_0,\ldots,t_6]]\) and identify the seven disks \(t_i=0\) at their centers through all terms of degree six that come from a common polynomial. Let \(R\) be the resulting subring of \(\prod_i A/(t_i)\). [Descent](DESCENT.md) constructs an ordinary rational algebraic \(K_0\) class on the abelian scheme over \(R\) with central character \(Z\). It uses a common distinguished central class, multiplication by two to separate the weights of the infinitesimal obstruction and ambiguity groups, and descent for the finite normalization. The use of all rational rotations tests a single obstruction in a free module. No matrix or rank varies with the number of tests.

After a single integral multiple and restriction to a sufficiently high intersection \(X\) of twelve polar cuts, the [rank reduction](FIXED.md) gives a rank-eight bundle of character \(8+bZ|_X\). A fixed high polar twist and four everywhere independent columns give the target of a four by four determinant. The kernel incidence has a divisor of primitive pairing
\[
                 -b\,t^{12}\,12!\,161280/5\ne0
\]
for cuts of class \(t\theta\). The [normal sections](JETS.md) give one linear right inverse of the map from the relative equisingular tangent space onto all seven coordinates. There is a single equisingular deformation through order six, with 1,716 common polynomial coefficients per coordinate. The seven analytic hyperplane families have precisely these jets and use the original coordinates.

At degree seven exactly one monomial is invisible, \(m=t_0\cdots t_6\). Its coefficient is a vector in a cokernel. For the line \(L\) of the determinant and node set \(\Sigma\), compute the critical value at each moved node and take the class of the list in
\[
           \operatorname{coker}\left(H^0(X,L)\longrightarrow
                                \bigoplus_{z\in\Sigma}L_z\right).
\]
The [obstruction calculation](MISSING.md) shows that its vanishing for the chosen jet is equivalent to lifting both individual ambient bundle jets used to represent the integral class. Their difference in \(K_0\) extends compatibly to every order. Each order admits a rank-eight representative on \(X\) with the same Hilbert polynomial. This has not given compatible **bundles** at all orders. The example at the end of [the fixed-rank proof](FIXED.md) explains the missing boundedness. The glued base has dimension six.

**The first mixed obstruction can be made zero.** [The stronger proof](TOWER.md) keeps the seven branches fixed and joins them to the full jet at every order. The resulting integral classes are compatible on the joined schemes with a single multiplier \(b\). Choose the rank-eight representative and the four by four determinant once, for example at truncation modulo \(\mathfrak m^{14}\). This one matrix then has a full seven-variable jet through degree thirteen. The seven unramified analytic branches agree with it through that degree. It includes 77,520 coefficients per scalar series, of which [1,716 are invisible on every hyperplane](receipts/111_tower.json). In particular the test above vanishes for that choice. The compatible classes do not yet bound the polar twists or fix a common representative for the entire tower.

### Across the missing parameter at a generic point

The [normal jet comparison](NORMAL_JETS.md) strengthens the construction. For each \(h\), glue the seven rings \(A/(t_i^h)\) along their common full point jet \(A/\mathfrak m^h\). [One compatible integral tower](NORMAL_UNION.md) gives rank-five representatives on these larger schemes with one choice of multiplier. This time every branch keeps the first \(h-1\) **normal derivatives along the entire branch**. We choose denominators and the integral preimage in the stronger diagram. No previously fixed representative is assumed to extend.

Now work over \(k=\overline{\operatorname{Frac}(A/(t_i))}\) and put \(x=t_i\). A bound on the maximal slope, or on sections over one test curve, is sufficient at \(x=0\) for representatives over just \(k[x]/x^h\) at arbitrarily high orders. The [return from the generic point](GENERIC_RETURN.md) gives one bundle over all seven variables after a possible further fixed multiple of \(b\). It preserves the central character up to that multiple. By itself this step does not identify the higher integral classes. [Checks 187](receipts/187_normal_jets.json), [188](receipts/188_normal_union.json) and [189](receipts/189_generic_return.json) test multiplication weights, the two limits and passage through a finite extension. The generic slope bound is still open.

### A single numerical arc and the integral class

A [numerical one-variable test](NUMERICAL_ARC.md) also suffices. Use \(t_j=x^{j+1}\) for \(0\le j\le6\), or just \(t_j=2^{j/7}x\). On either fixed arc, bounded central maximal slope for rank-five bundles with one character \(5+dZ|_X,\ d>0\) at arbitrarily high orders suffices for an ordinary bundle on the complete seven-variable family, allowing a fixed multiplier. The polynomial arc kills \(t_1-t_0^2\). The proof uses hyperbolic Ax-Lindemann on the moduli of the abelian varieties to show that the generic point of the arc nevertheless detects the algebraic locus of the whole graph.

After such a return [the Gaussian projector](GAUSSIAN_PROJECTOR.md) gives **exactly the prescribed integral classes at every full point jet** after one fixed multiplier. It uses the Fourier correction \(Z-144\theta^2\) after pushing from the fourfold, multiplication by \(2+i\) over a rotation of the base, and the weight comparison in the completed K-group. That projector alone only controls point jets. Section 17 gives a choice that also controls the whole branches. [Checks 190](receipts/190_gaussian_projector.json) and [191](receipts/191_numerical_arc.json) cover all 14,400 basis elements, the phase, the tangent equations and the Clifford bracket.

### Smoothness at the chosen center

The equisingular germ at the original eight-column determinant is [singular even after reduction](SOURCE.md). Two integrable tangent vectors changing the trivial source give a sum obstructed at second order by a nonzero matrix commutator. This remains true when the period is allowed to start moving in order two. This singularity does not preclude a seven-variable section.

A [revised presentation](ONE_BUNDLE.md) starts directly with four distinct flat source lines. The high-twist determinant resolution now identifies its equisingular lifting problem, up to freely liftable choices, with deformation of a single ambient bundle. One can take **rank 17 and the exact second character \(bZ\)** at every level of the joined family. [Check 116](receipts/116_one_bundle.json) verifies the two polar cancellations. The concrete representative contains a positive line. No stability or common ambient bundle between different orders is asserted.

[A rank-32 intermediate construction](SEPARATED.md) also gives that rank-17 conclusion while retaining formal smoothness of the auxiliary choices over the two original ambient bundles. It uses separated twists and distinct flat lines. The positive line in this presentation persists. Equisingular lifting now reduces to lifting the original pair without a new source commutator condition. [Check 117](receipts/117_separated.json) verifies the polar cancellation and degree signs.

[The degree criterion](DEGREE.md) identifies a sufficient bound to obtain a single analytic family by finite type parameter spaces. It suffices to keep the polar degree \(d\) of the generated halves of the rank-eight presentation bounded at arbitrarily high orders. The necessary inequality is \(d^2>3.895145378334b\), strengthened to \(d^2\ge24b\) for ambient generation or \(2d<t\). The latter is sharp for the positivity test alone. The [generic](PERSISTENCE.md) and [arbitrary generator](KERNEL_LINE.md) arguments explain why a small deformation of the high-twist compression cannot uniformly reduce the large positive slopes. An upper bound remains open.

## 6. Fixed rank, slope and the monad test

[The rank formula](INTERLEAVE.md) gives a **rank-five** bundle of exact class \(5+y_h|_X\) on the fourfold at every joined level and a **rank-17** bundle of exact class \(17+y_h\) on the sixteenfold. The central Hilbert polynomials stay fixed. The representatives at different orders need not agree as bundles. The explicit construction has a line \(H^{pa}\) mapping into it and does not give a uniform bound as the twists grow.

[The curve criterion](CURVE.md) shows that a uniform upper bound for the maximal slope of any such sequence on the fourfold would give a seven-variable analytic family, by boundedness and approximation. Equivalently one fixed negative twist on one fixed smooth test curve must have zero sections for all those central bundles. In the ambient version there is a separate [semistability obstruction](SEMISTABLE.md). For a full family with \(c_1=0,\ \operatorname{ch}_2=bZ\), slope semistability would require a fourth-character coefficient at least \(16b^2/r\) on a particular four-torus. The rank-17 polynomial construction has zero fourth character. This obstruction does not rule out a bounded positive maximal slope.

[The slope inequalities](TAILS.md) apply to any three-term monad with actual zero composition. Normalize the degree of \(H\) to one. For nonzero twists in multiples of \(a\), under the stated centering and internal slope hypotheses, a signed rank difference at any nonzero level requires \(\mu_{\max}\ge 3a/4\) when the four polar moments vanish. The numerical extremizer meets every slope inequality. [The map argument](MONAD.md) excludes it for polar powers and general bundles at level zero. The lower bound there is \(a-L\), where \(L\) counts all absolute slopes at zero and the final zero-level bundle has a generating twist below \(3a\). These are restrictions on presentations. No divergence for arbitrary representatives has been established.

[An explicit Euler monad](EULER.md) has nonzero positive columns and zero product over the whole joined base. Its highest block always retains a positive line, even after changing the maps. There is also a general cancellation result. Suppose a positive and a lower bundle have a slope gap \(g\) measured from the minimum of the upper to the maximum of the lower. Put \(D(F)=\tfrac12\sum\lambda_i(F)^2-\int_X\operatorname{ch}_2(F)H^2/H^4\) and \(\epsilon=1/(16e)\) for \(H=e\theta\). A nonsplit extension of the upper by the lower with \(g\ge 2\epsilon\) requires
\[
                \epsilon(g-\epsilon)\le D(\text{upper})+D(\text{lower}).
\]
[The extension argument](DEFECT.md) and [the arbitrary rank version](CUT_LEVELS.md) give an explicit bound beyond which all polar levels are individually exact and removable. This works for consecutive exponents, arbitrary flat twists, and even when the filtration is given only on the central fiber. The reduced monad has the same bundle on the entire joined scheme. The bound depends on the individual nonpolar blocks. A signed difference does not control those terms.

For a pair of unknown input bundles the [cohomology argument](COHOMOLOGY_WINDOW.md) gives a bound that is independent of their ranks and slopes. In a monad with opposite copies of the same twist polynomial in the middle and last terms, the original fifth-power bound on the width improves to \(O((1+\mu_{\max}(V))^2)\) in Section 22. With separate positive Koszul scales \(a,c\) in \(1-(1-T^a)^5\) and \(1-(1-T^c)^5\), [the integral equations](TWO_SCALES.md) confine bounded outputs to finitely many affine lines of scales.

For **unequal scales**, degree-zero inputs of equal rank up to 17, and nonnegative minimum slopes after the first twists, [the continuous slope bound](SCALE_BOUND.md) gives \(\mu_{\max}(V)>\max(a,c)\). This excludes every exceptional ratio under these hypotheses. [Checks 165](receipts/165_window.json), [166](receipts/166_scales.json) and [167](receipts/167_scale_bound.json) test the index, integral calculations and 13 exact certificates. Rank is relevant to the last proof. Lists of rank 1,608 at ratio \(1/2\) satisfy all its slope inequalities. No maps realizing these lists are claimed.

**One divisor modification cannot give a bounded sequence from the interleaved construction** at the twists specified in [the endpoint proof](DIVISOR_TEST.md). Require a locally free quotient on a polar Cartier divisor and the same final character after twisting. Rank one and four contradict [the second Chern calculation on the divisor](DIVISOR.md). Rank two forces a symmetry between sections of the original bundle and first cohomology of its dual. If the last nonzero twists match, the next counts still differ by one. In rank three the symmetry would equate a one-dimensional group with zero. This includes singular divisors with the indicated quotient. It leaves open more general changes and a bound or divergence for arbitrary representatives of the class.

## 7. Which divisor changes remain possible

[Two filtrations of the same bundle](TWO_FLAGS.md) give a necessary rank identity at every separated group of degrees. They also recover a smaller monad for the proposed bounded result. [The Pfaffian construction](PFAFFIAN.md) gives a positive control. From a known bundle \(V\), a surjection \(V\to\Theta^u\) with kernel \(J\) and a general alternating form, one gets \(E=J^\vee\oplus\Theta^{-u}\) of maximal slope at least \(u/4\). One divisor change on a divisor of class \(5u\theta\) recovers \(V\) exactly. Taking \(V=\mathcal O^5\) works over the joined base. This does not supply a bounded \(V\) with the required nonzero primitive coefficient.

Conversely in the displayed determinant choices of the Pfaffian proof, a bounded result at sufficiently large twists gives a lifted alternating bivector \(A\) with \(A\wedge A/2=s\nu\) and \(\iota_\nu A=0\), where \(s\) defines the divisor. On a **very general** fourfold cut by twelve members of \(|t\Theta|,\ t\ge6\), two cases fail.

1. A nonzero \(\nu\) with no divisorial zeros cannot have a nonempty reduced pure surface as zero scheme away from finitely many points. [The class identity](ZERO_SCHEME.md) forces zero third character in polar degree. For every integral surface in these cuts, [the canonical degree bound](REDUCED_SURFACES.md) gives \(K_{\widetilde S}\theta\ge12t\int_S\theta^2\) on a resolution. Equality forces a section of a fiber of an abelian surface quotient. In the reduced union all components must have equality, with pairwise intersections at most finite. But each such component loses at least four period directions while [the first-order equations](EXCESS.md) allow at most one. This extends [the normal case](RESOLVED_SURFACES.md).
2. If \(A\) has rank two everywhere at the center, its image plane cannot lift in all seven directions. [The fourth Chern identity](QUARTIC.md) would require \(300w^2=89375p^2+33800pb-5708b^2\) with a nonzero rational triple. Reduction modulo three and then nine rules this out. A change to rank four off the divisor is a separate case.

These arguments leave open a nowhere-zero \(\nu\), more general zero schemes and a matrix whose rank changes. They do not prove divergence for all representatives of \(5+y_h|_X\).

## 8. A rank-four criterion with five central sections

[The five-section criterion](FIVE_SECTIONS.md) gives a different equivalent form of the boundedness question in **integral algebraic K-theory**. On the fixed fourfold let \(H\) be very ample. It suffices to find rank-four bundles \(F\) of class
\[
                       5+y_h|_X-[H^{-u}],\qquad u\to\infty ,
\]
at arbitrarily large joined orders, and a single positive \(k\) such that five central sections of \(F(k)\) span outside codimension at least two. They only have to span on one suitable complete intersection curve and must come from the central fourfold. They need no lifts. There is no upper bound on \(u\).

In the easier case of generation everywhere, [the opposite kernel](RANK_FOUR.md) has a large slope line and a bounded quotient. In the general case the five maximal minors can vanish together on a large surface. Their ideal has degree linear in \(u\) and sectional genus quadratic in \(u\). [The Hilbert function argument](SLICE_LENGTH.md) and [the incidence proof](SLICE_LIFT.md) put the entire scheme on a divisor of class \(5kH\), counting multiplicities even if it is nonreduced. This recovers a bounded rank-five bundle which lifts with \(F\). [The flat correction](FLAT_CORRECTION.md) absorbs a possible discrepancy by at most 35 differences of bounded lines. [Checks 142](receipts/142_flat.json), [143](receipts/143_rank_four.json), [144](receipts/144_growth.json), [145](receipts/145_slicing.json) and [146](receipts/146_five_sections.json) test the arithmetic and the roles of the hypotheses. Existence of the required rank-four sequence for nonzero \(b\) remains open.

### If all such sections fail on a divisor

The [interleaved quotients](DIVISOR_GAP.md) already have spanning sections at the generic point. At input rank 17 their fixed divisor has exponent 1,234,137 out of 1,234,368 in units of the scale. A moment inequality forces a fixed divisor for a wider class of ordered presentations. In the stated three-term case the upper part of the last map would have to lose rank on the same divisor with the same multiplicity. [Check 147](receipts/147_divisor_gap.json) includes 1,080 tests with four matched moments.

There is a further sufficient condition which permits a divisor of **arbitrarily large degree**. On the center alone, suppose \(F_0\) has a line quotient on a polar Cartier divisor \(Y\) of class \(qH\). Let \(G\) be the elementary kernel. Either condition below suffices.

* If a fixed twist of \(G\) is generated off finitely many points, the quotient line is arbitrary. The [full Chern calculation](LINE_ESCAPE.md) and [the large line argument](ANY_LINE.md) force the required negative power, or reduce to a bounded quotient. One remaining eigenvalue pattern would give a normalized fourth Chern number tending to \(-1/4\). [Check 151](receipts/151_escape.json) tests the direction equations and [check 152](receipts/152_line_cases.json) compares the second and third characters.
* If five sections of a fixed twist of \(G\) span off codimension at least two, it suffices for the quotient to be a flat twist of \(H^{q-u}|_Y\), with \(u-q\to\infty\). [The modification proof](SMALL_DIVISOR.md) recovers a bounded rank-five bundle from a map even if the divisor quotient fails to lift separately. [Check 150](receipts/150_divisor_lift.json) includes the dual signs. The exact integral correction uses [the equations for the split sheaf](SPLIT_SHEAF.md) and [the scaling identity in dimension three](CROSSING.md). [Check 149](receipts/149_split.json) tests the 136 mixed quadratic equations, and [check 148](receipts/148_crossing.json) tests the degree limit on the scaling identity.

In these two criteria take the very ample unit \(H\) sufficiently high as specified in the proofs. The conditions concern the central bundle and require neither the chosen sections nor the modification to be supplied on the joined scheme. The resulting bounded representative is on that whole scheme. The converse constructions use a given bounded bundle. They have not provided the required representatives at nonzero primitive coefficient.

### Rank loss on curves and several changes

[The fourth moment](TWO_BLOCKS.md) forces at least two separated square blocks in the stated two-term presentations. For the interleaved examples the sections lose **at least two ranks along a curve**. This rules out a single line quotient with kernel generated off a finite set. If a proposed square map instead has finite corank-two scheme, [the length test](LENGTH.md) forces a line quotient below length \(2q+2\), or below \((q+1)(q+2)\) with only isolated singularities of its determinant. [Check 153](receipts/153_two_blocks.json) tests the square blocks and [check 154](receipts/154_length.json) tests the length calculation.

The first extension of the arbitrary line criterion uses three sections. The fixed twist of the kernel can lose rank on a curve if its evaluation has rank at least three except at finitely many points and at least one everywhere. The [incidence of relations among three sections](INCIDENCE_SURFACE.md) gives a surface. Its intersection with a rank-one Hermitian projector excludes the negative fourth coefficient without needing fourth Chern effectivity. Common zeros have a separate multiplicity test. [Check 158](receipts/158_incidence_surface.json) includes examples where the index inequality using the polarization alone misses the obstruction.

The [strongest version](CURVE_ESCAPE.md) permits **arbitrary rank loss along an arbitrary curve**, including common zeros of all sections there. Two third Chern inequalities survive. Testing them against sixteen projectors leaves only a possible large negative eigenvalue. [Changing the polarization](MIXED_SLOPES.md) then forces a quotient whose Euler characteristic grows faster than [the residual surface bound](RESIDUAL.md). Thus the arbitrary quotient line criterion still recovers the exact integral class. [Checks 159](receipts/159_residual.json), [160](receipts/160_mixed_slopes.json) and [161](receipts/161_curve_escape.json) test the estimates and the directional equations. For surfaces one needs some further information.

### When generation also fails on a surface

Suppose the evaluation minors have no common divisor and cut out a generically reduced surface \(S\) of bounded degree. Behavior in codimension three and four is unrestricted. Use \(H=e\theta,\ e>12t\). [The correction from the surface ideal](SURFACE_DEFECT.md) gives exact recovery in each of the following cases.

* The quotient line is polar up to a flat twist, with no prescribed exponent.
* The line is arbitrary and \(104\deg_H S < q(q-12t/e)\int_X H^4\). In particular any bounded degree works for \(q\to\infty\).
* The line is arbitrary, the divisor is smooth, every union of components of \(S\) is Cohen-Macaulay, and the fourfold comes from very general cuts with \(t\ge4\). There is no numerical threshold on the bounded degree in this case.
* For very general cuts with \(t\ge6\), [every integral modification divisor](BLOWUP.md) works for every line with no further condition on the bounded reduced surface. This includes nonnormal divisors.

The proof uses [a linear Euler bound](GENERATED_EULER.md) without assumptions on the singularities of a generated quotient. For the smooth divisor [lifting the normalized rank-one sheaf](INSIDE_DIVISOR.md) separates a moving surface from components inside the divisor. Their combined third character has opposite bounds. [Checks 162](receipts/162_generated.json), [163](receipts/163_defect.json) and [164](receipts/164_inside.json) test the estimates and both torsion cases. For an integral divisor, [lifting off points](PUNCTURED.md) suffices. Take a general threefold section and blow up the reduced curves on its divisor. For \(S'\subset Y\) reduced pure nonempty with \(H[S']=qH^2 A\), the strict inequality \(\int_X H^2 A^2>-\int_{S'} H^2\) contradicts the remaining character identities. The point correction was necessary in 1,617 numerical tests. See [182](receipts/182_reduced_surfaces.json), [183](receipts/183_punctured.json) and [184](receipts/184_blowup.json). A surface of unbounded degree remains outside this argument.

### Several changes

For the specified negative lines one can use [a whole chain of changes](MULTIPLE.md) at increasing exponents. A fixed twist must span off codimension two before the chain begins. A bounded rank-five bundle with the required central character then lifts with the final rank-four bundle. For boundedly many changes the **exact integral class** is recovered as well. [The comparison of complexes](FILTRATION.md) identifies the surviving terms of a separated monad in this case. A pair at the same twist can have zero signed rank and a nonzero extension class. [The transform argument](TRANSFORM_TWISTS.md) corrects the whole pair even when its two cohomology lines do not lift separately. [Checks 155](receipts/155_filtration.json), [156](receipts/156_transform_twists.json) and [157](receipts/157_multiple.json) cover the alternating ranks, integral polynomial identities and class signs.

## 9. The middle of a three-term monad

The opposite approach to growing twists is to divide slopes by large isogenies. It preserves the exact signed class. On the joined abelian scheme for any positive \(N\),
\[
        y_h=\sum_{j=1}^{33}(-1)^{j+1}\binom{33}{j}[1+jN]_*y_h .
\]
Write \(y_h=[D]-17\) by the rank-17 construction. The individual pushes, of ranks growing with \(N\), have arbitrarily small central slope bounds on every curve in units of the polar degree. The identity holds over the nilpotents and with integral coefficients by [the transform calculation](SMALL_PUSH.md). Those inputs alone **cannot** give a three-term monad at sufficiently large \(N\). This exclusion does not depend on a rank bound.

Here is the more general obstruction. Let \(P=[A\to E\to C]\) be a complex on the sixteenfold whose restriction to the fourfold is a monad with cohomology of character \(5+bZ|_X,\ b>0\). Require the complex to deform on one six-dimensional branch. Alternatively it suffices that the fourfold bundle deforms there and that the restriction maps on the self-Ext groups of \(P\) are isomorphisms through degree one and injective in degree two. A sufficient condition using the width of the twists is in [the outside term calculation](END_TERMS.md).

On a common multiplication cover measure exponents in coresolutions by polar lines in units of the pulled-back polarization. These are upper bounds for the initial sixteen terms, specified in the proof. For a shifted multiplication push the bound is the shift plus a constant divided by the square of the multiplier. Suppose \(A,C^\vee,E,E^\vee\) have upper bounds \(d\). Necessarily \(d\ge1/2\). [Taking the first nonzero normal term](DETERMINANTS.md) gives output maximal slope at least \(1/4\) in principal units, or \(1/3\) when \(d<1\), with no further condition on \(t\). For balanced outer shifts at opposite powers of magnitude at least one and middle bounds \(d\) on \(E,E^\vee\), [the two elliptic directions](ELLIPTIC_PAIR.md) strengthen the necessary middle bound to **\(d\ge1\)**, with the stated margins for errors.

The proof has three parts.

1. A [quaternionic plane test](PLANE_ENERGY.md) forces fourth degree at least \(9b^2/(455r)\) for a hyperholomorphic bundle of rank \(r\) and second character \(bZ\) on the sixteenfold, using divided polar powers. The negative eigenvalue on the plane is \(-6b\). [On a six-dimensional branch](SIXTH_DEGREE.md) the bound also applies if the reflexive extensions of the bundle loci are semistable on a set of positive measure. Here the fourth degree is zero by restriction to the fourfold.
2. A positive determinant on the unstable fibers therefore forces an exterior section at the center in degree one or two, possibly for the dual. On [one of two eight-dimensional halves](HALVES.md) the line of that section has at least one polar degree. The monad equation forces an ordinary contribution in the middle when the outer terms have the stated bounds.
3. Below one full degree with balanced outer terms the section is a plane in the middle bundle. On two coordinate elliptic curves the plane gives a rank-two bundle with determinant of degrees \((1,1)\), stable in both directions and with second Chern number one. The first elliptic direction forces an elementary change on a single fiber, which splits the bundle in the second direction.

[Checks 168](receipts/168_plane_energy.json), [169](receipts/169_sixth_degree.json), [170](receipts/170_halves.json), [171](receipts/171_small_push.json), [172](receipts/172_end_terms.json) and [173](receipts/173_elliptic_pair.json) give the numerical and exterior calculations. These are conditions on the terms and on certain ambient extensions. They do not force the output slope to grow with \(h\).

[Tracking the image of the bivector](SUPPORT_PLANE.md) allows upper bounds \(a\) for \(A,C^\vee\) with \(a\le d,\ a+d<1\) when \(d<1\). The degree-zero part in \(A\otimes C\) must be nonzero for one orientation. If \(A^\vee,C\) have upper bounds \(c\) with \(a+c<1\), this is impossible.

Even **without lifting any maps**, suppose just the middle term comes from the product with the two bounds \(d\le1\). If the outside characters are sums of integral polar exponentials of powers \(u\), counting multiplicities, the [four-moment inequality](TWIST_SIGNS.md) gives
\[
                     5+\sum_u(1-u^2)(1+13u^2)\ \ge\ 192b/5 .
\]
For positive integral \(b\) this forces at least 34 zero powers and at least 159 additional ones for each rank of absolute exponent two or more. It excludes every such presentation having only nonzero outer powers. [Checks 231](receipts/231_determinants.json), [232](receipts/232_support_plane.json) and [233](receipts/233_twist_signs.json) test the determinant, the cross component and the signed Euler polynomial.

### The Fourier test with arbitrarily many shifted pushes

Give the pushed terms arbitrary integer twists \(j\) and put \(r_j\) equal to the signed rank at that twist. Let \(d_j\) be the normalized degree of its signed first character after removing the twist. Suppose their polar coresolution bounds after removing their respective twists tend uniformly to zero. Then [the Fourier argument](FOURIER_LEVELS.md) proves
\[
       \mu_{\max}(V)\text{ bounded}\quad\Longrightarrow\quad
                         \sum_j (j^2 r_j+2j d_j)\ge8b
\]
eventually, without any bound on the number of levels or their exponents. The weighted sum is zero for the actual interpolation inputs whenever the total character is as required. Thus all such monads have divergent maximal slope. With a fixed range of shifts and an ambient complex lifting on one six-dimensional branch, [the moving-period argument](FOURIER_BRANCH.md) forces the same inequality without assuming a slope bound. In this case those interpolation presentations fail altogether.

The proof recovers each graded complex using a gap in its transformed cohomology. Two test twists then force the transformed support to have dimension at most two. A surface can occur only in degree 15, so its sign is negative. This gives a positive semidefinite test on the corrected second character at every level. The target fails it in the block of multiplicity 21. [Checks 185](receipts/185_fourier_levels.json) and [186](receipts/186_fourier_branch.json) include both transform directions and passage to a general cut.

The first character in this formula matters. The support argument kills corrected characters above codimension two. A curve in the transform can retain a corrected first character. [Check 193](receipts/193_first_character.json) tests the degree term against all 120 skew words and includes the curve counterexample to dropping it. It vanishes directly on the specified interpolation inputs.

### Rational twists, including dense sets of auxiliary exponents

Give each input its rational shift \(v\) and an interval \([v-\delta_v,v+\delta_v]\) using the error after removing the shift. Allow signed ambient characters \(e^{v\theta}(r_v+\beta_v Z)\), with sums and ordered extensions as specified in [the interval argument](DENSE_LEVELS.md). Suppose the maximum length of a connected component of the interval union tends to zero. The number of components and the denominators can grow without bound.

Bounded maximal slope now forces **at least 15 distinct twists in a single shrinking component containing a fixed rational point**. The net primitive coefficient on this component is positive. The bound rises to 17 if the last two primitive moments vanish separately, for example for nonpolar inputs at integer shifts and rational polar auxiliaries. In particular, disjoint intervals at distinct exponents cannot work. The proof uses [moving rational cuts](MOVING_CUT.md) and [three elliptic coordinates](THREE_AXES.md) to bound signed primitive sums independently of the spacing. The [limiting transform](REAL_LEVELS.md) requires a negative polar correction. [The integer rank lattice](COLLIDING_LEVELS.md) forces the collision count. These are necessary conditions. A signed example with 17 exponents meets the rank moments alone.

The [Fourier support test](FOURIER_CORE.md) forces middle cohomology along a surface of flat twists in the required component. It also bounds the flat-line symmetries of its central part under the indicated filtration. [A second application of the rank formula](SECOND_INTERLEAVE.md) gives rank-17 representatives of the exact same joined class with only finitely many exceptional flat parameters in middle degrees on one side of zero. Using these representatives, **arbitrarily many rational polar auxiliaries cannot repair the integer-shifted interpolation**. An explicit rule choosing between two representatives also excludes arbitrary rational shifts under the shrinking-component hypothesis. These choices do not preserve arbitrary preassigned maps.

[Checks 192](receipts/192_real_levels.json), [194](receipts/194_colliding_levels.json), [195](receipts/195_core.json), [196](receipts/196_moving_cut.json), [197](receipts/197_three_axes.json), [198](receipts/198_dense_levels.json) and [199](receipts/199_second_interleave.json) test these calculations, including a growing chain of short intervals whose union still covers the entire unit interval.

## 10. Further restrictions and a finite test for equality

At rank five [the fourth-degree bound](CENTRAL_ENERGY.md) already holds for a **single semistable reflexive sheaf on the Gaussian sixteenfold** with \(c_1=0,\operatorname{ch}_2=bZ,\operatorname{ch}_3=0\). No moving semistable family is required. For a stable equality case of arbitrary rank \(r\) write
\[
 \operatorname{ch}_4=h a^2 Z^2/(2r),\qquad
 \operatorname{ch}_6=k a^3 Z^3/(6r^2).
\]
[The primitive triple calculation](TRIPLES.md) gives \(h\ge4/7,\ k\ge5h^2/14\) and \(r\ge4\). It uses the whole seven-direction obstruction kernel. [The flat twist theorem](FLAT_LOCUS.md) also gives [a full minor condition](FULL_MINORS.md) on projectively flat presentations. After any rational hyperholomorphic shift and restriction to any rational quaternionic subspace, the maximum rank of the compressed slopes must equal the dimension of their joint image. At equality every vertex has a vertex at distance at least eight in a graph of complex rank-two steps.

The stronger [matrix of minors](MINOR_GRAM.md) has 12,870 rows. For a polynomial character
\[
           \operatorname{ch}=r\sum_{j=0}^8 c_j(a/r)^j Z^j/j!,
            \qquad c_0=c_1=1,\quad c_2=h ,
\]
[one even and one odd matrix](MINORS_REDUCTION.md) decide its positivity exactly. This form of the character is automatic at ranks through seven, and holds after continuous color averaging in all ranks. The principal test \(c_4\ge6h^2/31\) contradicts the upper bound \(6h^2/35\) from rank four. Thus **the total rank of any nonzero irreducible solution is at least five**. At rank five [the exact test](RANK_FIVE_TEST.md) leaves
\[
                   0.586945065817<h<0.731106764962 .
\]
The test thresholds are two irrational roots of the supplied determinant. Throughout the remaining interval the full matrix has rank 4,862. For any polynomial character that passes, its rank is at least 4,840. In the real symmetric chart a projectively flat list with such a polynomial character needs at least that many distinct spatial slopes. Averaging can raise rank, so the last count cannot be inferred for a general list by averaging alone.

[Checks 222](receipts/222_minor_gram.json), [223](receipts/223_rank_five_test.json), [224](receipts/224_minors_reduction.json) and [225](receipts/225_minor_ranks.json) give the Gaussian pairings, Newton and Sturm calculations, the 128 integer matrix blocks and the rank count.

There is a **finite-order criterion** on one real direction with rationally independent entries. For \(n\) stable factors counted with multiplicity it suffices to solve
\[
                      x(t)^2=-t o_A \pmod {t^{\max(2,n)}}
\]
with a nonflat factor present. The constant term may be nonzero. [A minimizing change of bases](FINITE_RAY.md) over Laurent series loses at most \(n-1\) orders and produces weight-semistable square-zero arrows. Taking their stable factors and imposing the contracted real equation gives an exact curved solution. The rational return then gives the stable equality case.

[The finite module argument](JORDAN_LAYERS.md) covers complexes with changing differentials. If a nonflat stable type has nonzero alternating multiplicity, length \(2n\) suffices for \(n\) remaining slots after central cochain cancellations. The proof uses a gap between lengths of Jordan blocks and a bound on the power of \(t\) acting trivially up to homotopy.

For a fourfold monad assume it extends at the center to the product, with first self-Ext surjective and second self-Ext injective under restriction. Suppose its central terms are filtered in decreasing order by polar twists of hyperholomorphic stable bundles. [The split version](POLAR_LEVELS.md) already forces an individual corrected stable solution at first order when each level splits. [The extension version](FILTERED_LEVELS.md) gives a full stable solution if the output maximal slope stays bounded at arbitrarily high orders. **No bound on the ranks of the terms is needed for this implication.** Strong Artin approximation retains the actual center of each sufficiently high bounded lift, so its particular presentation can be tested to any finite order. Neither the polar filtrations nor the Ext comparison have been proved for arbitrary rank-five lifts.

## 11. Reducing the bound to rank two near one surface

The [surface neighborhood argument](SURFACE_TUBE.md) now reduces the ordinary problem to line subsheaves on **one fixed surface**. This applies either to the fourfold or to the sixteenfold. Take \(d-2\) sufficiently ample cuts to a smooth surface \(S\). Keep the first normal derivatives of the transition functions, since the ordinary degree on \(S\) forgets the primitive class.

At every joined order there is a [rank-two bundle](RANK_TWO_TUBE.md) of exact integral class \(2+y_h\) on a neighborhood of \(S\). This replaces a global rank-five or rank-17 bundle while allowing arbitrary failure in codimension at least three. A bounded version on successively thicker neighborhoods, even just on the point jets and allowing one fixed positive multiplier, is equivalent to the ordinary class criterion of [the Gaussian projection](GAUSSIAN_PROJECTOR.md). The proof recovers a formal bundle, then blows up the relative surface. The exceptional divisor is ample relative to the projective space of the normal directions. [SGA 2, Expose XII, Theorem 3.1](https://arxiv.org/pdf/math/0511279#page=125) applies since the divisor fibers have depth two. Pushforward recovers the specified normal derivatives.

For the explicit rank-two bundles the normalized maximal slopes in units of \(H\) are \(4a\) and \(14a\), respectively, with \(a\) a sufficiently large input twist at that order. [A single polar quotient](TUBE_DIVISOR.md) on any polar divisor cannot bound this construction as \(a\) grows. Preserving the second character forces the divisor degree to be four times the exponent of the quotient line. Either the original line remains or the divisor map extends and gives another positive line. A quotient given only on the test curve without the polar condition must have divisor degree at least \(18a-o(a)\) or \(66a-o(a)\) under the indicated choice of scales.

On the **product**, there is also a bound independent of construction. For central second character \(bZ\), the maximal surface slope in units of \(\theta\) at all sufficiently high orders satisfies
\[
                       \boxed{\ \mu_{\max}\ge \lfloor2\sqrt b\rfloor+1.\ }
\]
In fact [a polar line of at least that degree](POLAR_LINE.md), up to flat twist, maps nontrivially to each sufficiently high member of every bounded sequence. Two facts enter here.

* No [semistable reflexive sheaf of rank at most three](LOW_RANK_HULLS.md) on the marked product has zero first class and second character \(bZ,\ b>0\). Higher characters are unrestricted. The proof uses normal translations on a smooth subtorus avoiding the singularities. For rank three, [the restricted obstruction kernel](MISSING_PAIR.md) still has 6,356 pivots. The surviving pairing has determinant \(-288b^2\).
* The effective class \(m^2\theta^2-bZ\) requires \(m^2\ge4b\). The [endpoint](EFFECTIVE_ENDPOINT.md) is attained by three types of Gaussian subtori but is impossible on a simple period. All conormals at equality miss a common open set of covectors. That would give a nonzero invariant form vanishing on a curve generating the simple variety.

[Checks 205](receipts/205_surface_tube.json), [206](receipts/206_rank_two_tube.json), [207](receipts/207_tube_divisor.json), [208](receipts/208_low_rank_hulls.json), [209](receipts/209_missing_pair.json), [210](receipts/210_effective_endpoint.json) and [211](receipts/211_polar_line.json) test these calculations. [Rank four is now excluded as well](FOUR_HULLS.md) on the product, with arbitrary higher characters. In the stable case the [tangent cone argument](CONE.md) actually removes all singularities through rank thirteen. It uses [Chen and Sun's identification](https://arxiv.org/pdf/1912.09561#page=4) of the limiting sheaf and cycle for different metrics on the same holomorphic stalk. The resulting projective bundle is invariant under spatial rotations. Its mixed Chern coefficient on a quadric times the color line rules out the last candidate for nonzero curvature in low rank. A [rank-fourteen symplectic quotient](LOCAL_CONE.md) attains this local cutoff. For strictly semistable rank four, [six metric directions](SIX_METRICS.md) and [a quadratic with one omitted variance](ONE_MISSING.md) handle two factors. The three-factor proof chooses two omitted axes with the same image of the test plane.

[Checks 226](receipts/226_cone.json), [227](receipts/227_local_cone.json), [228](receipts/228_six_metrics.json), [229](receipts/229_one_missing.json) and [230](receipts/230_four_hulls.json) test the compact group representations, local projector, first-class spaces, all quadratic coefficients and the paired omissions.

The uniform lower bound is finite. It does not imply divergence for all representatives, or transfer unchanged to rank five on the fourfold.

## 12. What must grow if support is fixed

There is a separate criterion by surface cycles on the fourfold. [Positive flat sheaves](SURFACE_NORMS.md) on the point jets suffice with just a fixed surface class \(aZ+c\theta^2,\ a\ne0\). There is no need to bound the genus or smaller embedded sets. [Signed perfect complexes](SIGNED_SURFACE.md) work too, provided the **sum** of the positive and negative lengths at generic surface points, weighted by degree, stays bounded. A projection to the plane records traces of monomials. Over the limiting function field, rationality of the determinant series of [one generic quadratic](QUADRATIC_MOMENTS.md) recovers the entire signed configuration with integral weights. The ordered finite cover gives the ordinary class.

After one fixed multiplier the tower can be represented by [compatible supported classes](FIXED_SUPPORT.md) on a single union of smooth surfaces. Even their signed central multiplicities are fixed. Yet the [support obstruction](SUPPORT_GROWTH.md) can force their absolute lengths to tend to infinity. Take all the defining ample classes close to a common nonpolar class. Every surface in the union has strictly positive pairing with \(\theta(T_2-T_1)\) for the two indicated elliptic factors. The pairing vanishes on every ordinary lift. Finite rank of the monomial matrix would produce a nonempty effective specialization in that union, a contradiction. The obstruction depends on the imposed support, so it cannot rule out a bounded construction with moving supports.

[Checks 200](receipts/200_fixed_support.json), [201](receipts/201_surface_norms.json), [202](receipts/202_signed_surface.json), [203](receipts/203_quadratic_moments.json) and [204](receipts/204_support_growth.json) include the congruence and moment calculations, a false positive with linear tests alone, and all 66,049 ordered products in an explicit separating family.

## 13. Matching slope growth with moving points

There is an explicit bound **independent of the period order** if one fixes the normal thickness of the testing surface instead. Write \(\mathcal Z(n)\) for the relative scheme cut out by the \(n\)-th powers of the \(p=d-2\) sections of \(H^v\). Use the product or cuts over [the algebraic period chart](ALGEBRAIC_FIELD.md). For each \(n\ge2\) the [point construction](RECTANGULAR.md) gives a rank-two bundle of trivial determinant on \(\mathcal Z(n)\) over the **whole seven-variable ring**. Its integral K-class on every point jet is \(2+m y_h^0\) restricted there, with a single fixed multiplier. Its maximal slope on the central surface is
\[
           w=\left\lceil\sqrt{(d+7)R^2+C}\right\rceil,\qquad
           R=\lfloor\kappa/e\rfloor+pnv+3 ,
\]
where \(H=e\theta\), \(K_Y=\kappa\theta\), and \(C\) is a fixed nonnegative cost for expressing the central character by pairs of divisors. Thus the bound is linear on the joint neighborhoods. The [integral point correction](POINT_MOTION.md) uses all seven parameter differentials in addition to the spatial ones. There is no asserted compatibility as \(n\) changes.

For a different approach, let the point scheme on the thickening be \(D\) graphs, distinct on the central surface, projecting by the \(p\) normal coordinates \(x_i\). If their K-class comes from an ambient rank-zero class with trivial determinant, [the residue calculation](POINT_TRACES.md) forces
\[
                  \deg_x\sum_{r=1}^D f(z(P_r(x)))\le\deg f
                                  \pmod{(x_i^n)}
\]
for all polynomials in the other affine coordinates \(z\). For fixed \(D\), even **one** normal thickness
\[
                          n>\max(2D,D-1+\delta)
\]
at arbitrarily high period orders suffices for the ordinary class criterion, assuming the ambient classes have central second character \(aZ+c\theta^2,\ a\ne0\). Here \(\delta\) bounds the degrees of the equations of the ambient variety. The [finite reconstruction](FINITE_POINTS.md) uses a second derivative of the polynomial of the projected points. The absence of a simple pole in a rational derivative forces every root to be linear in the projection variables.

The unconditional point construction uses order \(n^2\) points on the reduced surface. This cost is sharp in order for the following inputs.

* Require the point graphs on the **whole central thickness** to come from a fixed list of general nonpolar divisor pairs and arbitrary many general polar pairs of degrees \(a_i,a_i\). The periods can change every graph independently. For the indicated nonzero primitive coefficient and \(w^2=C+\sum_i a_i^2\), every such solution already has \(w\ge c_0 n-c_1\) at first order in the periods, with \(c_0>0\) independent of the auxiliary degrees. The [matching upper and lower bounds](POINT_COST.md) use the actual slope in the rank-two extension.
* The proof recovers [separate velocities](VELOCITIES.md) from the period differential. For transverse pairs it forces \(n\le 31B+63\) on the fourfold and \(n\le151B+1383\) on the product, where \(B\) sums the individual generating degrees in [the exterior calculation](TRANSVERSE_PAIRS.md). A product of two ample classes horizontal in all seven directions is a polar square up to scale. At least one individual pair therefore cannot move.
* [Two low-degree equations](TWO_EQUATIONS.md) improve the dependence on the auxiliary degrees to \(\sqrt{\sum_i a_i^2}\) for general pairs. The proof covers every sublist by specializing to a grid tiled by squares. A special transverse pencil defeats the two-equation estimate. Even so, [that fixed pencil](PENCIL_VELOCITIES.md) permits only bounded normal thickness, regardless of its number of fibers.

These estimates do not prove divergence for arbitrary point schemes or for the global rank-five problem. In particular the data of a central finite set on the reduced surface alone do not impose the full central-thickening hypothesis.

[Checks 212](receipts/212_algebraic_field.json), [213](receipts/213_point_motion.json), [214](receipts/214_rectangular.json), [215](receipts/215_point_traces.json) and [216](receipts/216_finite_points.json) test the field change, residue pairing, upper bound, polynomial cutoff and the last coefficient in the root test. [Checks 217](receipts/217_velocities.json), [218](receipts/218_transverse_pairs.json), [219](receipts/219_two_equations.json), [220](receipts/220_point_cost.json) and [221](receipts/221_pencil_velocities.json) test the velocities, degree bounds, square packings, pole removal and the rank loss at a nontransverse intersection.

### Losing the positive line by deformation

Suppose a rank-two bundle on the surface has a positive line with distinct simple zeros \(P\) and flat determinant. If the canonical system twisted by twice the line and the inverse determinant separates \(P\), [the square of the obstruction](SECTION_SQUARE.md) forces the line to survive to order \(\lceil h/2\rceil\) in any lift modulo the \(h\)-th ideal power, allowing its flat part to move. It survives to all orders in a formal lift. The [two grids with deleted cells](GRID_SECTIONS.md) prove this for the actual high-degree examples with 11 and 23 general auxiliary pairs. Deforming these central bundles therefore leaves their large maximal slope. [Checks 234](receipts/234_section_square.json) and [235](receipts/235_grid_sections.json) include nonreduced and incomplete evaluation controls.

### Two equations or known central components

Suppose two equations of degrees \(a,b\) in the chosen surface-cut units contain the moving finite schemes on the full normal box and meet the testing surface properly. With the ambient class condition at arbitrarily high period orders, [one box of thickness \(2(a+b)+3\)](CLOSED_RESIDUE.md) suffices for the ordinary class. There is no bound on the number of points. The proof extends a local fraction with the two denominators and tests its exterior derivative with the two squared denominators. Even if the intersection has multiple components, the closed fraction gives a class supported on their union in de Rham cohomology.

If the central graphs on the entire box come from a fixed list of normal varieties meeting pairwise in codimension at least two on each, [the individual equations lift](LIFT_EQUATIONS.md) once the thickness meets the bound there. This recovers the embedded components to the given period order. Each step uses a trace on top forms and then the ordinary trace to restore the last normal coefficients. [Checks 236](receipts/236_closed_residue.json) and [237](receipts/237_lift_equations.json) cover the derivative, the two normal losses and the restored coefficient.

## 14. A sufficient normal order from two frames

There is now an explicit sufficient thickness for a surface neighborhood bundle **of any rank**, with no hypothesis on its presentation or zero schemes. The two orders must be distinguished. Fix the normal thickness \(n\) and allow arbitrarily high period jets, or work over the entire period ring. Impose trivial determinant and an ambient second character as in [the finite test](FINITE_TUBE.md). These conditions include the exact point-jet class.

Let \(F\) be the central surface bundle of rank \(r\), use the sufficiently high cutting line \(L\) as the twist unit, and choose \(\rho\ge1\) such that \(F(\rho)\) is generated. Put \(C=\sum_{i\in\mathbb Z}h^1(S,F(i))\). For fixed bounds on \(\rho,C\), the ordinary class criterion follows if
\[
                        n\ \ge\ 4r(\rho+2\sqrt C)+2d-3 ,
              \qquad d=4\ \text{or}\ 16 .
\]
By [the surface slope calculation](SLOPE_COST.md) a thickness of order \(O((1+M)^2)\) suffices for maximal slope at most \(M\). In particular **sub-square-root growth in the normal thickness would suffice** for bundles on the boxes over the full period ring. If the ordinary criterion fails, their maximal slopes grow at least as \(c_0\sqrt n-c_1\), with \(c_0>0\). The known construction costs linear growth. This alternative does not settle the maximal slope on the original joined bundles where only one period jet is supplied at each order.

The argument uses [two frames](FRAME_RESIDUE.md) sharing \(r-1\) columns on the exceptional divisor of the blowup. A cubic trace cancels, giving a closed numerator after two normal orders are removed. On the threefold fibers of the blowup the negative twist vanishings suffice to extend it. [Summing the losses](TELESCOPE.md) along simultaneous twists and normal lengths replaces a linear cohomology cost by its square root. [Checks 238](receipts/238_frame_residue.json), [239](receipts/239_finite_tube.json), [240](receipts/240_telescope.json) and [241](receipts/241_slope_cost.json) give the frame, resolution, cohomology and slope calculations.

## 15. A single jet using two frames

For **any** rank-five representative on the original joined base, write \(M\) for its maximal slope on the central fourfold in the fixed ample units. There is a constant \(C>0\) independent of the order and representative such that
\[
                 \log h>C(1+M)^8
                    \quad\Longrightarrow\quad
           \text{the seven-variable ordinary class criterion}.
\]
Thus \(M=o((\log h)^{1/8})\) along one subsequence suffices. If that criterion fails, **every** representative has \(M\ge(\log h/C)^{1/8}-1\). This is a conditional lower bound. The actual side of this alternative is open. The ordinary class gives point-jet representatives after a possible fixed multiplier by [the Gaussian projector](GAUSSIAN_PROJECTOR.md). For the normalized choice in Section 17 there is now also a return on the full branches.

The bound needs just the order \(h\) point jet, or even one generic line in [algebraic period coordinates](SPIN_CHART.md). On this line the [lifted frames](LIFTED_FRAMES.md) cost a twist of order \((1+M)^2\) independent of \(h\). This uses the Smith form of a single cohomology differential. With more parameters the same estimate can fail. Their [closed fraction equations](RESIDUE_CHART.md) have bounded degree in the scalar unknowns and at most a constant times \((1+M)^8\) equations and variables. For a presentation with \(N\) variables and degrees \(d_i\), the [order argument](ORDER_BOUND.md) uses \(h>N(\prod_i d_i)^2\). It finds a dominating component **through the specified center**, retaining the marking even when the fourfold cuts move. The constants depend on the fixed presentations. No optimality of the exponent is claimed.

[Checks 242](receipts/242_spin_chart.json), [243](receipts/243_lifted_frames.json), [244](receipts/244_residue_chart.json) and [245](receipts/245_order_bound.json) give the seven-dimensional kernel, the restriction and lifting costs, the cocycle and derivative signs, and the order calculation with nilpotent and disjoint-component controls.

## 16. One pole improves both order estimates

The bounds in Sections 14 and 15 improve to **linear** growth in the surface slope and a **fourth power** in the original fourfold estimate. For any rank-five representative over the joined base of order \(h\), with central maximal slope \(M_X\) in fixed polar units, the new sufficient inequality is
\[
                         \log h>C(1+M_X)^4 .
\]
Thus a subsequence with \(M_X=o((\log h)^{1/4})\) suffices for the ordinary class criterion. If that criterion fails then **all** the representatives have \(M_X\ge(\log h/C)^{1/4}-1\). This is still a conditional alternative. The [full statement](LINEAR_COST.md) gives the dependence on the two orders separately for bundles confined to surface neighborhoods.

The main change is that **one equation** of degree \(m\) on a neighborhood of order \(n\ge3m+4\) suffices. A determinant need only be a nonzero section on the central scheme. It may vanish everywhere on the reduced surface. The [pole argument](ONE_POLE.md) uses pole orders one, two and three for the two-, three- and four-forms. The [matrix identity](FRAME_POLE.md) clears these denominators before restriction to the nilpotents. It needs the cubic term in the change of frames. The resulting lift can be complex. To recover the prescribed rational Hodge class the [period argument](SUPPORTED_PERIODS.md) uses countability of rational subspaces in the marking and [Deligne's rational coniveau theorem](https://arxiv.org/pdf/2003.02199#page=4). No smoothness of the support divisor is assumed.

There are two consequences on the normal neighborhoods over the whole period ring, with the ambient class condition.

* For [points](POINT_THRESHOLD.md), if the ordinary criterion fails, the number of points counted by surface length is at least \(Hn^2/(d(d-1)3^d)+O(n)\), with \(H\) the surface degree. This includes signed lists and nonreduced finite complete intersections in arbitrary position. For a rank-two extension by a line this gives slope at least \(n/\sqrt{d(d-1)3^d}-O(1)\) in the chosen units.
* For [any fixed rank](NORMAL_RANK.md), sublinear slope growth in \(n\) suffices for the ordinary class. The key estimate counts sections with prescribed leading normal order. At some order they have a nonzero determinant polynomial in the normal directions. This gives the [linear sufficient thickness](LINEAR_COST.md). Consequently under failure of the ordinary criterion the linear growth in [the known example](RECTANGULAR.md) is sharp in order.

[Checks 246](receipts/246_one_pole.json), [247](receipts/247_frame_pole.json) and [248](receipts/248_supported_periods.json) cover the pole complex, the matrix identities and the finite equation counts. [Checks 249](receipts/249_point_threshold.json), [250](receipts/250_normal_rank.json) and [251](receipts/251_linear_cost.json) cover the two filtrations, rank losses, normal polynomials and the two independent growth variables.

## 17. The whole union and the test on the central determinant

Put \(P=t_0\cdots t_6\), \(R_h=A/(P^h)\). The [integral construction](WHOLE_TOWER.md) now works on these rings. For each pair of thickened branches it enforces equality on all of \(A/(t_i^h,t_j^h)\), including every order in the other five variables. It gives compatible classes \(\xi_h\) on the corresponding abelian schemes with trivial determinant and central character \(bZ\) for a single positive integer \(b\). They restrict to a choice in both previous towers. For each \(h\) there is an actual rank-five bundle on the fourfold of class \(5+\xi_h|_{\mathcal X}\). The bundles themselves may change with \(h\).

For this choice, existence of the ordinary rational class is **equivalent** to the existence of a single bundle on \(\mathcal X_A\) with the exact integral classes \(5+m\xi_h|_{\mathcal X}\) at every order for some fixed \(m>0\). One simultaneously obtains the analogous rank-17 bundle on the abelian scheme. This gives the same equivalence for uniformly bounded maximal slope at arbitrarily high joined orders, allowing that fixed multiplier. It leaves open whether a bound holds. The positive result about classes does not decide it.

The comparison first [constructs tensor correspondences](KIMURA.md) on the singular bases and [fixes rational lifts](NORMALIZED.md) by [the abstract section theorems in O'Sullivan](https://arxiv.org/pdf/0908.0626#page=44). The degree-one generators have no ambiguities because both axes detect the infinitesimal kernel on line bundles. This gives exact agreement in rational K-theory on every thickening required for [the gluing](WHOLE_UNION.md). The [integral proof](WHOLE_TOWER.md) includes the conormal terms at the singular base and the first derived limit. Applying \(\psi^2-2\) then makes the determinant trivial integrally. [Checks 254](receipts/254_kimura.json), [255](receipts/255_normalized.json), [256](receipts/256_whole_union.json) and [257](receipts/257_whole_tower.json) test the signs, tensor constants, intersection orders and annihilator.

There is also a [central test](CORANK_CURVE.md) for a bounded sequence. Allow five generically independent maps \(H^{a_i}P_i\to V\) from polar powers with flat twists, of either sign. Write \(m=-\sum a_i\), \(K_X\equiv\kappa H\). When the determinant has arbitrary isolated singularities and at most disjoint smooth singular curves of constant transverse type \(xy=z^N\), [the bound](TRANSVERSE_CURVE.md) is
\[
                          \mu_{\max,H}(V)\le3(m+\kappa)
\]
in units of \(H\). The twists themselves need no advance bound. The proof keeps the Euler term of the scheme cut out by the four-row minors. Replacing that scheme by its reduction can change the answer. Conversely a bounded family has such frames with bounded determinant by taking general sections after one common twist. [Checks 252](receipts/252_corank_curve.json) and [253](receipts/253_transverse_curve.json) cover 625 curve examples and 15,390 weighted matrix presentations.

## 18. A rank-two test off arbitrary curves

The central determinant test now allows **any singular locus of dimension at most one**. For five generically independent columns as above the [surface calculation](JACOBIAN_SURFACE.md) gives
\[
                       \mu_{\max,H}(V)<10(m+\kappa+1).
\]
Two lifted derivatives cut an integral surface containing the entire scheme of four-row minors. On this surface both the kernel of the cofactor map and its dual inject into the same split bundle. This controls the Euler correction even for points embedded on the curves. [Check 258](receipts/258_jacobian_surface.json) tests the constants and 480 Koszul computations.

There is a further reduction in the required rank. For each order, write \(V\) for the rank-five representative and choose \(a\) sufficiently large for it. Take [the cokernel](OPEN_TWO.md) of a general map
\[
          \mathcal O(-10a)^3\oplus\mathcal O(-11a)
                    \longrightarrow V(-9a)\oplus\mathcal O(4a).
\]
It is a rank-two bundle off a relative curve, has trivial determinant and central second character \(bZ\). Its maximal slope is exactly \(4a\). The positive line [persists in actual deformations](OPEN_SQUARE.md) even on this open. The proof uses a local square that can vanish on a nonzero class for a nonreduced curve.

For a positive result it suffices to find **any** rank-two bundles off curves at arbitrarily high orders with central first class zero, fixed second character \(bZ|_X\) for some \(b>0\), and bounded maximal slope of the central reflexive extensions. The curves may vary without a degree bound. [The return proof](OPEN_RETURN.md) stabilizes the images of the pushforwards. Conversely the ordinary class would give one rank-five bundle and hence one such presentation at all orders with fixed \(a\).

There is a [finite version](FINITE_IMAGE.md). From one length \(h\) bundle off a curve, one recovers a flat perfect extension off finitely many points at length at least \(\lceil h/(L+1)\rceil\), with \(L=O((1+M)^4)\) in the maximal slope \(M\). The extra codimension restores the ambient two-form class and gives [the same fourth-power test](OPEN_RATE.md) as in Section 16. [Checks 259](receipts/259_open_return.json), [260](receipts/260_open_two.json), [261](receipts/261_open_square.json), [262](receipts/262_finite_image.json) and [263](receipts/263_open_rate.json) cover the images, Chern classes, local square, interval length and order estimate.

## 19. When the large twist can disappear

The nonreduced curve question has two different answers. In the rank-two construction of Section 18 [the line persists for every Cartier divisor on the same smooth surface](ROW_RESCUE.md), including nonreduced ones. For [arbitrary strictly increasing two-term presentations](TWO_GAPS.md) with the stated centered blocks the second character forces a unique positive top line. In contrast, [a three-term monad with product zero on the whole base](DOUBLE_CURVE.md) removes a positive line of arbitrary degree \(p\) via an actual deformation off a curve. Its central singular scheme on a new surface is \(C_0+2T\). Away from the special parameter the slope returns to \(4a\), which still depends on the period order. [Checks 264](receipts/264_row_rescue.json), [265](receipts/265_two_gaps.json) and [266](receipts/266_double_curve.json) cover both answers.

With nonsplit outer lines at opposite levels \(-p,p\), [a simultaneous estimate](OPPOSITE.md) over a six-dimensional branch gives
\[
 \liminf_{p\to\infty}\frac{\mu_{\max,\theta}}{\sqrt p}
             \ge \sqrt{2}\ \text{in rank two},\qquad
             \ge 1/\sqrt{5}\ \text{in rank five}.
\]
[Examples with the primitive class](SHARP_OPPOSITE.md) attain the rank-two constant and the finite inequality with the middle slope defect included. They are bundles off a relative curve. [Checks 267](receipts/267_opposite.json) and [268](receipts/268_sharp_opposite.json) verify the two losses, the alternating product and the sharp slopes.

For the full rank-five character there is [a linear bound](OUTSIDE_GAP.md) when both outer terms are polar sums and the middle has descending blocks with characters \((r_i+b_iZ)e^{u_i\theta}\) and \(\sum b_i u_i^2\ge0\). If \(P\) is the least nonzero absolute outer twist, a maximal slope below \(P/4\) forces exactness at **every** nonzero level on the center. The proof uses the convex function \((t^4-P^2t^2)_+\). Even with many small twists [one nonsplit high inclusion](OUTSIDE_COST.md) costs order \(p^3\) in the fourth moment and hence at least order \(p^{3/4}\) in maximal slope under the same sign. [Checks 269](receipts/269_outside_gap.json) and [270](receipts/270_outside_cost.json) include signed and split controls. No unconditional conclusion about all rank-five representatives follows from these block conditions.

## 20. Signed support and one equation

The [fixed surfaces](FIXED_SUPPORT.md) give compatible supported classes. There is a quantitative sufficient test on a single generic period line, even when the ranks and number of terms in their representatives vary. For any perfect complex supported in codimension at least two with central second character \(\alpha Z+\beta\theta^2,\ \alpha\ne0\), let \(D\) be the sum of the lengths of the **derived central** cohomology modules at the generic surface points multiplied by the degrees of the surfaces. Count both parities positively. On the fourfold,
\[
         \boxed{\qquad\log h>C(1+D)^2
                          \quad\Longrightarrow\quad
                         \text{the ordinary class criterion}.\qquad}
\]
Thus if no ordinary class exists, even on the fixed set of surfaces with prescribed signed multiplicities the total lengths must grow at least as \(\sqrt{\log h/C}-1\). The argument uses a [shorter interval of the period jet](SHORT_TRACE.md) to represent signed multiplication traces by two commuting actions. It then [varies the projection](SIGNED_COST.md) through degree two to recover all components of the two-form near a smooth test surface.

There is a stronger condition with **no length bound**. On the generic surface of a generic linear projection to a plane, let \(s\) be the signed trace of multiplication for the restricted complex. If some section \(r\) of degree \(b\) on this surface is nonzero centrally and \(s(rg)=0\) for every affine polynomial \(g\) in a frame, then [the same conclusion](FIBER_RELATION.md) holds for \(\log h>C(1+b)^4\). This uses the full order. The coefficients of \(r\) may be rational functions of arbitrary degree in the plane point and projection parameters. Equality of ordinary K-classes on the generic surface alone does not identify the traces.

For a **global** section there are three useful tests.

* [Local homotopies](CARTIER_COST.md) suffice with no rank factor. [Annihilation of cohomology](HALF_JET.md) on the derived restriction to half length suffices on surface supports. [The last layer](LAST_LAYER.md) shows why the same deduction at full length would fail.
* [Six projections](LOCAL_RESIDUE.md) detect all two-form coefficients at the generic surface points. [Three suffice](FEWER_PLANES.md) for a generically smooth equation with the stated independence along its normal.
* [A single fixed projection](VERTICAL_POLE.md) suffices when the equation is a smooth fiber parameter along the support apart from finitely many points. [Weighted singularities](WEIGHTED_POLE.md) are also allowed with the stated conditions on the whole jet. These results use closedness and a one-form correction. An arbitrary omitted curve can obstruct the extension of that correction.

[Checks 271](receipts/271_cartier_cost.json), [272](receipts/272_half_jet.json), [273](receipts/273_last_layer.json) and [274](receipts/274_local_residue.json) test the local calculation. [Checks 275](receipts/275_short_trace.json), [276](receipts/276_signed_cost.json) and [277](receipts/277_fiber_relation.json) test the two quantitative bounds. [Checks 278](receipts/278_vertical_pole.json), [279](receipts/279_fewer_planes.json) and [280](receipts/280_weighted_pole.json) cover the fixed projections. No bounded relation is known here for the compatible tower.

## 21. Sharp growth with both ends nonsplit

For every joined order \(h\) there are three-term monads on the **whole fourfold** representing the exact integral class \(5+y_h|_X\), and likewise on the thicker union for the chosen \(\xi_h\). In units of one fixed very ample line \(L=\Theta^e\), for all sufficiently large \(p\) divisible by 16 at this order, the outer lines are \(L^{-p},L^p\), both ends are nonsplit, and
\[
                       c\sqrt p\le M\le C\sqrt p .
\]
Here \(M\) is the central maximal slope and the constants are independent of \(h,p\). This establishes sharpness of the exponent in Section 19. Section 23 increases the lower constant in rank five, leaving the optimum open. It also shows the importance of the sign condition for the stronger fourth-moment estimate there.

[The four-moment argument](MOMENT_COST.md) realizes an arbitrary rank-zero polar correction at rank five. The generating twist needed depends on the first four signed moments and the input bundle. Large individual twists can cancel. In [the new monad](FIVE_SHARP.md) a null correlation bundle on a divisor of degree 2048 cancels a cubic term in the fourth moment. A matrix with four rows and five signed cofactors then gives the product zero identically over the full base. The cohomology \(W\) lies between \(U(-1)\) and \(U(1)\) for a modified rank-five bundle \(U\) with all slopes \(O(\sqrt p)\). The construction starts from a representative at order \(h\), which affects the threshold on \(p\).

For fixed input and growing \(p\) one has [an explicit cohomology profile](FIVE_PROFILE.md). In particular \(h^2(W)\sim L^4 p^3/3\), and \(H^2(W(-p/16))\ne0\). The sixth power of the maximal slope in [the general dimension bound](SIXTH_COST.md) is therefore sharp. [Checks 281](receipts/281_moment_cost.json), [282](receipts/282_five_sharp.json), [283](receipts/283_cofactor_monad.json), [284](receipts/284_five_profile.json) and [285](receipts/285_sixth_cost.json) test the correction, divisor, monad, profile and bound.

## 22. A sharp quadratic bound on generation and cohomology

At fixed rank and first two Chern classes on a fixed smooth polarized complex projective variety, [regularity is at most \(C(1+M)^2\)](QUADRATIC_REGULARITY.md). Here \(M\) bounds the maximal slope from above, \(M\ge0\). This gives generation on any full local base where the bundle is already given. It works in dimensions four and sixteen. The preceding monads show that the exponent for regularity is sharp on the fourfold. They can be made from an input of maximal slope \(M_h\) for every multiple of 16 above \(C'(1+M_h)^4\).

In a finite projection to projective space the key point is to [bound splitting on a conic through any prescribed point](CONIC_SLOPE.md). A [ruled surface swept out by conics](CONIC_NEF.md) then bounds quotient degrees on **all** curves. It uses the smooth case of [an elementary modification](FRACTIONAL_CURVE.md). An earlier [three-dimensional estimate](THREE_SPACE_NEF.md) using [point multiplicities](PLANE_POINTS.md) already gives the [sharp quadratic cutoff for middle cohomology](QUADRATIC_WINDOW.md). In particular the width of a shared twist polynomial in Section 6 is at most \(O((1+M)^2)\). [Checks 286](receipts/286_fractional_curve.json), [287](receipts/287_plane_points.json), [288](receipts/288_three_space_nef.json), [289](receipts/289_quadratic_window.json), [290](receipts/290_conic_slope.json), [291](receipts/291_conic_nef.json) and [292](receipts/292_quadratic_regularity.json) cover the estimates and the projection degrees.

## 23. What the second-character defect measures

For a central bundle \(E\) of fixed rank in polar units \(H\), write \(\lambda_i\) for its slopes with rank multiplicities and
\[
              D(E)=\frac12\sum\lambda_i^2-
                      \frac{\operatorname{ch}_2(E) H^{d-2}}{H^d}.
\]
Two consequences follow from [a plane cohomology estimate](PLANE_DEFECT.md).

* In the opposite-end monad of Section 19 on the **whole** fourfold, the earlier limiting lower bound \(M^2/p\ge1/5\) in principal units is [strictly improvable](STRICT_FIVE.md). Near that value, Riemann-Roch requires order \(p^3\) in second cohomology of the middle term, while the plane estimate would allow only \(o(p^3)\). The explicit numerical increment is very small. This step uses the full character.
* For a fixed-rank bundle \(G\) on a fourfold period jet with central fiber \(E\), suppose \(2\operatorname{rk}(E)\operatorname{ch}_2(E)-c_1(E)^2=\alpha Z+\beta\theta^2\) with \(\alpha\ne0\). Neither coefficient needs a bound. Even allowing arbitrarily large individual slopes, [the ordinary class criterion follows](DEFECT_RETURN.md) if
\[
                              \log h>C(1+D(E))^2 .
\]
This applies to the middle of any fixed-rank monad with polar outer lines and the prescribed output. The [column count](ORDERED_COLUMNS.md) takes different twists at the different slope levels. Their **signed sum** controls [the pole degree](MIXED_FRAME.md). This avoids a bound on the largest absolute twist.

The defect can be measured up to constants by first cohomology on a general surface at [at most one twist per group of nearby slopes](FEW_TWISTS.md). For the prescribed rank-five output a bound at just [two fixed consecutive twists](TWO_TWISTS.md) suffices. A single twist can miss growing slopes on the surface alone. The latter examples are not known to come from fourfold lifts.

[Checks 293](receipts/293_plane_defect.json), [294](receipts/294_strict_five.json), [295](receipts/295_mixed_frame.json), [296](receipts/296_ordered_columns.json), [297](receipts/297_defect_return.json), [298](receipts/298_few_twists.json) and [299](receipts/299_two_twists.json) cover these calculations.

## 24. Reproduction and limits of the checks

The [current brief](LAB_NOTES.md) gives the latest decisions and [the detailed history](HISTORY.md) indexes the other constructions, exclusions and corrections. The scripts test the explicit arithmetic, finite linear algebra, graphs, formal coefficient rules and planted failures. The geometric arguments, infinite-family deductions and applications of cited theorems are in the linked proofs. In particular the sample fault in [the mixed coefficient check](receipts/110_mixed.json) does not compute the unknown global obstruction.

From this directory, run the following with Python 3.12 and assertions enabled.

~~~sh
python3 -B verify_99_replay.py
~~~

The runner copies the numbered scripts into an empty temporary tree and compares the JSON results with [the saved receipts](receipts/). Add the flag below to include the original Wave 2 checks for receipts 33 through 38 from the sibling directory, read-only.

~~~sh
python3 -B verify_99_replay.py --wave2
~~~

Individual scripts can be run on their own. The two large enumerations in 35 and 51 include optional local C++ acceleration and a Python fallback. The [replay receipt](receipts/99_replay.json) records the list of passed checks and the independent changes rejected across receipts.
