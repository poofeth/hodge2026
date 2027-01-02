# A Fourier sign for each level of a bounded monad

Let \(B=E_i^{16}\) and \(X\subset B\) be the smooth fourfold cut by twelve members of \(|t\Theta|\), with \(t\ge1\). Let \(P\) be a three-term monad on \(X\), in degrees \(-1,0,1\), with cohomology bundle \(V\) of rank five and character \(5+bZ|_X,\ b>0\) fixed. This proof only requires the **central** monad. A lifted monad must of course also satisfy the product equation over its entire base.

At an integer level \(j\) allow terms
\[
         \Theta^j\otimes [a]_*D\otimes R,\qquad R\in\operatorname{Pic}^0(B),
                  \qquad c(D)/a^2\le\delta .                           \tag{1}
\]
Here \(D\) is a bundle on \(B\), and \(c(D)\) is the bound on the first sixteen terms of polar coresolutions of \(D\) and its dual in [the small push calculation](SMALL_PUSH.md). The numbers \(a>0\) can be different in all entries. Allow flat lines with the same twists. Allow sums, extensions and direct summands at the level, then restrict to \(X\). More generally the three terms on \(X\) can have these successive quotients in descending order of level. There is **no bound on the term ranks, number of levels or size of the twists**.

For sufficiently small \(\delta\) the maps preserve the filtration. At each level the graded triple lifts uniquely as a complex on \(B\) with the given terms. Write \(P_j\) for this ambient complex **after subtracting the twist \(j\)**. Use \(r_j\) for its signed rank, meaning middle minus both outside ranks. The following holds for every fixed \(M\) and sufficiently small \(\delta>0\) depending on \(M,b,X\). If \(\mu_{\max}(V)\le M\), then

* only boundedly many levels, in a fixed interval, can have nonexact \(P_j\),
* \(\operatorname{ch}_i(P_j)=0\) for every \(i>2\) at each level, and
* the negative cohomological Fourier transform of \(\operatorname{ch}_2(P_j)\) is the class of an effective surface or zero on the dual sixteenfold. In particular the following matrix test is necessary.
\[
                         T(\operatorname{ch}_2(P_j))\succeq0.          \tag{2}
\]
Here \(T\) uses [the trace convention](TRACE_BOUND.md). Effectivity implies the matrix test. We do not need the converse.

There is one qualification on the first bullet if just the restricted graded complexes, without a chosen ambient monad, are used. The proof below shows that an exact level on \(X\) at either end is exact on \(B\) as well, using the small bound in (1).

Put \(c_j=\operatorname{ch}_1(P_j)\), \(d_j=\int_B c_j\theta^{15}/16!\). For a sequence with \(\delta\to0\),
\[
       \frac12\sum_j (j^2 r_j+2j d_j)<4b
             \qquad\Longrightarrow\qquad\mu_{\max}(V)\to\infty         \tag{3}
\]
when the strict inequality holds along the sequence. Indeed injectivity of degree-four restriction and additivity give
\[
 \sum_j\operatorname{ch}_2(P_j)=bZ-\tfrac12\big(\sum_j j^2r_j\big)\theta^2
                                        -\sum_j j\theta c_j .
\]
The eigenvalues of \(T(Z)\) are \(48,-8,8,0\), and \(T(\theta^2)=-2I\). For a real divisor \(c\) with Hermitian matrix \(M\), \(T(\theta c)\) is minus the action \(v\wedge w\mapsto Mv\wedge w+v\wedge Mw\). Its expectation on each normalized skew word of [the trace convention](TRACE_BOUND.md) is \(-2\operatorname{tr}(M)/16\), since the skew matrix is unitary before normalization. Here \(\int_B c\theta^{15}/16!=\operatorname{tr}(M)/16\). Testing the block of multiplicity 21 now gives \(\sum_j(j^2r_j+2jd_j)\ge8b\).

For the [integral interpolation](SMALL_PUSH.md), each push of the rank-17 input has corrected first character zero and corrected second character a multiple of \(Z\), and the other inputs are flat. In any actual presentation by these inputs with arbitrary integral shifts, sums and extensions, the left side of (3) is zero. In fact (2) excludes any nonzero multiple of \(Z\) at a level, of either sign. Thus the shifts allowed here cannot cure the slope problem when the push bounds tend to zero. This includes the addition of canceling polar terms and copies in arbitrary degrees. For a direct summand of a push the corrected character needs to be checked again, or one may apply (3) as stated. The divergence is conditional on having the indicated presentations. It is not an assertion about arbitrary representatives of the integral class.

## Cohomology in the two directions

Use \(\delta<1/4\). For an input of (1) with the shift removed, further twist by a rational polar amount \(w\) on a multiplication cover clearing its denominator in the polarization. Any additional flat twist is allowed. If \(w<-\delta\), there is no cohomology on \(B\) below degree sixteen. Indeed on a common cover all the indicated coresolution terms are negative lines, so only top cohomology occurs on them, and the last cokernel is placed in degree sixteen. One descends the vanishing by trace. For \(w>\delta\) use the dual coresolution and Serre duality to get only degree zero. These calculations hold after any finite common multiplication pullback, in the original units. Tensor products work by adding the bounds and using the total coresolution. The same vanishing passes through extensions and summands.

For Hom between corrected inputs at the same level the costs add to less than \(1/2\). Negative Koszul terms of the restriction to \(X\) have only top cohomology. Thus in degrees zero and one restriction gives isomorphisms and the given graded arrows lift with their zero product. For Hom from a higher to a lower level even the untwisted Hom bundle, including its level difference, has the negative vanishing. On \(X\) the resulting cohomology starts in degree \(16-12=4\). Hence the monad preserves the level filtration, and Hom and first Ext from high to low vanish. These arguments also allow doing the within-level extensions and taking summands on \(X\). Extension classes and idempotents lift by the stated isomorphisms.

## Removing levels at the ends

When the output slope is bounded the \(V\)'s form a bounded family by [the fixed polynomial criterion](CURVE.md). A fixed number of steps of a coresolution on \(X\) by sums of positive powers of \(\Theta\) thus use bounded exponents, for \(V\) and its dual. This follows by dualizing successive presentations of bounded families by fixed negative twists. Consequently the Hom and first Ext from any sufficiently high level to \(V\) or \(V^\vee\) vanish. For example tensor the first two steps of the coresolution with the dual level and use the negative vanishing on \(X\). Its remaining cokernel is placed in degree two.

Now use the [end removal argument](OUTER.md) for \(A\to E\to C\). For the highest level use primes, with the lower quotients given subscript zero. The inclusion \(C'\to C\) lifts first to \(E/A\) by vanishing of first Ext towards \(V\), then to \(E/A'\) by vanishing towards \(A_0\). Its image lies in \(E'/A'\) by vanishing of Hom towards \(E_0\). The induced section is also a left inverse. On \(E'\) the difference from the projection vanishes first modulo \(A\), by vanishing of Hom towards \(V\), and then modulo \(A'\) by vanishing towards \(A_0\). Thus the level is exact. This uses the filtration and works without a splitting between the levels. The quotient complex is again a monad with output \(V\), by exactness on residue fibers. Repeat, then dualize to treat the low levels. This removes all but a fixed interval independently of the original ranks.

## Recovering one graded piece

We explain why the **ambient complexes \(P_j\)** in that interval are bounded objects in the derived category. Here bounded means belonging to finitely many algebraic families of perfect complexes on a fixed projective variety, over finite type parameter spaces after stratification. In particular this controls the families of cohomology sheaves of both their transforms and the duals of their transforms.

For the boundedness operations below, cones of arbitrary morphisms between two bounded families are again bounded. Take the relative derived Hom followed by proper pushforward on the product parameter space. Stratify so its degrees in question are computed by finite free complexes with differentials of constant ranks. Cocycles give a finite type family of maps and hence cones, working on affine charts. The analogous assertion for ordinary cohomology truncation follows by flat stratification of cohomology sheaves so truncation commutes with taking fibers. One can take smooth reduced strata and use resolutions on the smooth products. Derived pullback, tensor with a fixed bundle, closed pushforward here and integral transforms with a fixed perfect kernel preserve this boundedness, by properness, perfection on the smooth varieties and base change. The same construction works over a fixed finite type base of smooth projective families.

Let \(K\) be the current complex on \(X\) obtained by successively quotienting by the highest remaining levels. Initially it represents \(V\). Suppose its top level is \(j\). Pull back by multiplication by two, using \(X'=[2]^{-1}X\), and twist by \(\Theta^{2-4j}\). A symmetric principal line can be used, with any discrepancy absorbed by a flat twist. The top level on \(B\) is now
\[
                        G=[2]^*P_j\otimes \Theta^2 .
\]
Its terms have only degree-zero cohomology after every flat twist. The lower levels have negative exponents even with their costs, so on \(X'\) their derived global sections start in degree \(16-12-1=3\), including every flat twist. The same lower bound applies to the **cone of restriction** from \(G\) to \(G|_{X'}\), since its negative Koszul twists start with \(-4t\). This calculation only uses the gap directly below the level under study.

Let \(\Phi\) be the Fourier transform with normalized Poincare line and \(\iota':X'\hookrightarrow B\). The cohomology bounds on all flat twists give
\[
                 \Phi(G)\ \simeq\
             \tau_{\le1}\Phi\!\left(\iota'_*
                      ([2]^*K\otimes\Theta^{2-4j})\right).             \tag{4}
\]
Indeed the maps from the top level to its restriction and then to the whole current complex have cones starting in degree at least three after transformation. The transform on the left lives in degrees \(-1,0,1\). The fiber bounds imply the same bounds on the complexes of sheaves, by taking minimal free complexes at points. In (4) the pullback of \(K\) uses the induced cover of \(X\).

In particular if the single graded complex is exact on \(X\), (4) with that complex alone gives \(G=0\) by [Mukai inversion, Theorem 2.2](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/BDBEBAC584BE15236C2D62C383A34245/S002776300001922Xa.pdf/duality-between-dx-and-with-its-application-to-picard-sheaves.pdf#page=4). Thus \(P_j=0\) in the derived category on \(B\) by faithful flatness, including at the removed ends.

In the fixed interval (4) and inversion bound \(G\) for bounded \(K\). Untwist and push down by the finite cover. Then \(P_j\) is a summand by trace. Summands of a bounded family are bounded here. For instance take the finite type space of idempotents using relative Hom and stratification. One may also just use the cohomology sheaves after the desired transforms of the pushdown, on which the images of the induced idempotents form bounded families by flat stratification. To see boundedness of the summand complex itself, bound its ordinary cohomology sheaves in this way and rebuild by finitely many truncation triangles with bounded connecting maps as above. Quotienting \(K\) by its top subcomplex is another cone between bounded families. Induction proves the claim. This step does not bound the terms of the original presentation.

## The two arbitrarily small test twists

Put \(\widehat P=\Phi(P_j)\) and let \(\widehat\Theta\) be the dual principal line. We show that
\[
  \mathcal H^s(\widehat P)=0\quad(s\notin[15,17]),\qquad
  \mathcal H^s(\widehat P^\vee)=0\quad(s\notin[-1,1]).                 \tag{5}
\]
The dual here is the derived dual. Choose a positive integer \(n\) large enough for positive Serre vanishing on all the cohomology sheaves of the two bounded families, with generation after the same twist. The interval and the families just obtained used only \(\delta<1/4\). We may therefore impose the additional condition \(\delta<1/n\) without changing \(n\).

By the projection formula,
\[
 R\Gamma(\widehat P\otimes\widehat\Theta^{\pm n})
       = R\Gamma(P_j\otimes\widehat\Phi(\widehat\Theta^{\pm n})).
\]
Here \(\widehat\Phi\) uses the same Poincare line in the opposite direction. On the multiplication by \(n\) cover its value on the positive line is a direct sum of lines of exponent \(-n\) in degree zero. Its value on the negative line is a direct sum of lines of exponent \(n\) in degree sixteen, up to flat factors. Indeed pull back along the polarization homomorphism of the line and use the translation identity for its Poincare line. A change from \(-n\) to \(n\) on the base is inversion and preserves the exponents. In original units the two bundles have exponents \(-1/n,1/n\). The positive and negative vanishing tests for the three terms of \(P_j\) show that **both** complexes of sections on the left live in degrees 15 through 17. For the positive twist this gives the first assertion of (5) by our uniform Serre choice. For the negative twist use duality in dimension sixteen to obtain the second assertion with degrees \(16-[15,17]=[-1,1]\).

At a generic point of a maximal component of the support of \(\widehat P\), the cohomology sheaves have finite length in a regular local ring of dimension equal to the codimension \(c\). Ordinary duality sends a nonzero finite length module in degree \(s\) to a nonzero module in degree \(c-s\), since only top Ext occurs. The spectral sequence has just that one Ext column. By (5) we must have \(c\ge14\). If \(c=14\), the only possible \(s\) is 15. Thus \(\operatorname{ch}_{14}(\widehat P)\) is **minus** the effective cycle of lengths on the two-dimensional components, and all lower characters vanish.

The cohomological transform carries codimension \(i\) to \(16-i\) on the torus, by the mixed degree of the Poincare class and Riemann-Roch. This proves vanishing above codimension two and the surface assertion. It leaves the first character unconstrained by support dimension alone, since that transforms to codimension fifteen. For example the structure sheaf of a coordinate elliptic curve placed in degree 15 satisfies both support bounds (5) and has nonzero character in codimension fifteen. Its dual has cohomology in degree zero. This explains the term \(2j d_j\) in (3). For the matrix sign, on a diagonal real Hermitian class \(h_D\) the transform of \(e^{h_D}\) is \(\det D\,e^{-h_{D^{-1}}}\). Expand into complementary minors, or integrate the two mixed line entries in each coordinate. Unitary change of frame gives the same complementary exterior-power formula for every Hermitian \(D\), by continuity at singular \(D\). In degree two there is a plus sign on the complementary minor. Thus the coefficient matrix of the negative transform of \(h_D^2/2\), identified by complementary oriented pairs and possibly transposed, is \(-\Lambda^2D=T(h_D^2/2)\). This extends linearly to all real \((2,2)\) forms, since products of real \((1,1)\) forms span after polarization and complexification. An effective surface on an abelian variety gives a positive semidefinite matrix, by averaging its integration current over translations as in [the degree proof](DEGREE.md). This proves (2).

[Check 185](receipts/185_fourier_levels.json) tests the truncation ranges, dual degrees, complementary minor signs and both possible signs of the target class. The [branch version](FOURIER_BRANCH.md) removes the hypothesis of a bounded output for a related class of ambient monads.
