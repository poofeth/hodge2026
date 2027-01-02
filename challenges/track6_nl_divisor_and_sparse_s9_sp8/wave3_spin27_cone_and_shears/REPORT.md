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

For the 86 orbits of [Wave 2r](../../../docs/WAVE2R_K24_86ORBIT_WITNESS_BRANCHES_BOUNDARY_AND_MUKAI_L4_CLOSURE.md), merge edges lying in a common simple four-cycle, taking the transitive closure. Two consecutive edges in different classes have a unique middle subspace. The product of their matrices must vanish for each pair of labels. The independent label spaces for different intermediate flat types follow from the character decomposition of a finite isogeny. Reordering intervening matrix loops reduces their commutators to shorter words and opposite-edge products. Induction shows the same vanishing with **any** string of intervening loops. Thus an irreducible system uses only one class of edges.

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

For a pair of unknown input bundles the [cohomology argument](COHOMOLOGY_WINDOW.md) gives a bound that is independent of their ranks and slopes. In a monad with opposite copies of the same twist polynomial in the middle and last terms, the width is \(O((1+\mu_{\max}(V))^5)\). With separate positive Koszul scales \(a,c\) in \(1-(1-T^a)^5\) and \(1-(1-T^c)^5\), [the integral equations](TWO_SCALES.md) confine bounded outputs to finitely many affine lines of scales.

For **unequal scales**, degree-zero inputs of equal rank up to 17, and nonnegative minimum slopes after the first twists, [the continuous slope bound](SCALE_BOUND.md) gives \(\mu_{\max}(V)>\max(a,c)\). This excludes every exceptional ratio under these hypotheses. [Checks 165](receipts/165_window.json), [166](receipts/166_scales.json) and [167](receipts/167_scale_bound.json) test the index, integral calculations and 13 exact certificates. Rank is relevant to the last proof. Lists of rank 1,608 at ratio \(1/2\) satisfy all its slope inequalities. No maps realizing these lists are claimed.

**One divisor modification cannot give a bounded sequence from the interleaved construction** at the twists specified in [the endpoint proof](DIVISOR_TEST.md). Require a locally free quotient on a polar Cartier divisor and the same final character after twisting. Rank one and four contradict [the second Chern calculation on the divisor](DIVISOR.md). Rank two forces a symmetry between sections of the original bundle and first cohomology of its dual. If the last nonzero twists match, the next counts still differ by one. In rank three the symmetry would equate a one-dimensional group with zero. This includes singular divisors with the indicated quotient. It leaves open more general changes and a bound or divergence for arbitrary representatives of the class.

## 7. Which divisor changes remain possible

[Two filtrations of the same bundle](TWO_FLAGS.md) give a necessary rank identity at every separated group of degrees. They also recover a smaller monad for the proposed bounded result. [The Pfaffian construction](PFAFFIAN.md) gives a positive control. From a known bundle \(V\), a surjection \(V\to\Theta^u\) with kernel \(J\) and a general alternating form, one gets \(E=J^\vee\oplus\Theta^{-u}\) of maximal slope at least \(u/4\). One divisor change on a divisor of class \(5u\theta\) recovers \(V\) exactly. Taking \(V=\mathcal O^5\) works over the joined base. This does not supply a bounded \(V\) with the required nonzero primitive coefficient.

Conversely in the displayed determinant choices of the Pfaffian proof, a bounded result at sufficiently large twists gives a lifted alternating bivector \(A\) with \(A\wedge A/2=s\nu\) and \(\iota_\nu A=0\), where \(s\) defines the divisor. On a **very general** fourfold cut by twelve members of \(|t\Theta|,\ t\ge6\), two cases fail.

1. The zeros of a nonzero \(\nu\) cannot consist of a nonempty pure surface which is a normal local complete intersection, even with isolated singularities. [The class identity](ZERO_SCHEME.md) requires total normal degree zero. [The conormal argument](FIBER_SURFACES.md) and [its extension to a resolution](RESOLVED_SURFACES.md) identify a component with a section of the inverse normal determinant as a fiber of an abelian surface quotient. That would lose at least four period directions, while [the first-order equations](EXCESS.md) allow it to lose at most one. Every remaining component lifts in all seven directions. Such a component has self-intersection divided by degree at least \(5/13\) by [the integral lattice](SURFACE_LATTICE.md). [Varying the cuts](MOVING_CUTS.md) bounds that ratio by \(297/800\) at normal degree zero and forces strictly positive normal degree in this case.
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

The proof uses [a linear Euler bound](GENERATED_EULER.md) without assumptions on the singularities of a generated quotient. In the last case [lifting the normalized rank-one sheaf](INSIDE_DIVISOR.md) separates a moving surface from components inside the divisor. Their combined third character has opposite bounds. [Checks 162](receipts/162_generated.json), [163](receipts/163_defect.json) and [164](receipts/164_inside.json) test the estimates and both torsion cases. A surface of unbounded degree remains outside this argument.

### Several changes

For the specified negative lines one can use [a whole chain of changes](MULTIPLE.md) at increasing exponents. A fixed twist must span off codimension two before the chain begins. A bounded rank-five bundle with the required central character then lifts with the final rank-four bundle. For boundedly many changes the **exact integral class** is recovered as well. [The comparison of complexes](FILTRATION.md) identifies the surviving terms of a separated monad in this case. A pair at the same twist can have zero signed rank and a nonzero extension class. [The transform argument](TRANSFORM_TWISTS.md) corrects the whole pair even when its two cohomology lines do not lift separately. [Checks 155](receipts/155_filtration.json), [156](receipts/156_transform_twists.json) and [157](receipts/157_multiple.json) cover the alternating ranks, integral polynomial identities and class signs.

## 9. The middle of a three-term monad

The opposite approach to growing twists is to divide slopes by large isogenies. It preserves the exact signed class. On the joined abelian scheme for any positive \(N\),
\[
        y_h=\sum_{j=1}^{33}(-1)^{j+1}\binom{33}{j}[1+jN]_*y_h .
\]
Write \(y_h=[D]-17\) by the rank-17 construction. The individual pushes, of ranks growing with \(N\), have arbitrarily small central slope bounds on every curve in units of the polar degree. The identity holds over the nilpotents and with integral coefficients by [the transform calculation](SMALL_PUSH.md). Those inputs alone **cannot** give a three-term monad at sufficiently large \(N\). This exclusion does not depend on a rank bound.

Here is the more general obstruction. Let \(P=[A\to E\to C]\) be a complex on the sixteenfold whose restriction to the fourfold is a monad with cohomology of character \(5+bZ|_X,\ b>0\). Require the complex to deform on one six-dimensional branch. Alternatively it suffices that the fourfold bundle deforms there and that the restriction maps on the self-Ext groups of \(P\) are isomorphisms through degree one and injective in degree two. A sufficient condition using the width of the twists is in [the outside term calculation](END_TERMS.md).

On a common multiplication cover measure exponents in coresolutions by polar lines in units of the pulled-back polarization. These are upper bounds for the initial sixteen terms, specified in the proof. For a shifted multiplication push the bound is the shift plus a constant divided by the square of the multiplier. Suppose \(A,C^\vee,E,E^\vee\) have upper bounds \(d\). Necessarily \(d\ge1/2\). If \(4d-2<t\) the output maximal slope is at least \(1/4\) in principal units, or \(1/3\) when \(d<1\). For balanced outer shifts at opposite powers of magnitude at least one and middle bounds \(d\) on \(E,E^\vee\), [the two elliptic directions](ELLIPTIC_PAIR.md) strengthen the necessary middle bound to **\(d\ge1\)**, with the stated margins for errors.

The proof has three parts.

1. A [quaternionic plane test](PLANE_ENERGY.md) forces fourth degree at least \(9b^2/(455r)\) for a hyperholomorphic bundle of rank \(r\) and second character \(bZ\) on the sixteenfold, using divided polar powers. The negative eigenvalue on the plane is \(-6b\). [On a six-dimensional branch](SIXTH_DEGREE.md) the bound also applies if the reflexive extensions of the bundle loci are semistable on a set of positive measure. Here the fourth degree is zero by restriction to the fourfold.
2. A positive determinant on the unstable fibers therefore forces an exterior section at the center in degree one or two, possibly for the dual. On [one of two eight-dimensional halves](HALVES.md) the line of that section has at least one polar degree. The monad equation forces an ordinary contribution in the middle when the outer terms have the stated bounds.
3. Below one full degree with balanced outer terms the section is a plane in the middle bundle. On two coordinate elliptic curves the plane gives a rank-two bundle with determinant of degrees \((1,1)\), stable in both directions and with second Chern number one. The first elliptic direction forces an elementary change on a single fiber, which splits the bundle in the second direction.

[Checks 168](receipts/168_plane_energy.json), [169](receipts/169_sixth_degree.json), [170](receipts/170_halves.json), [171](receipts/171_small_push.json), [172](receipts/172_end_terms.json) and [173](receipts/173_elliptic_pair.json) give the numerical and exterior calculations. These are conditions on the terms and on certain ambient extensions. They do not force the output slope to grow with \(h\).

## 10. Reproduction and limits of the checks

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
