# A fixed range of polar shifts cannot repair the small pushes

Consider a sequence of three-term complexes \(P\) on the marked Gaussian sixteenfold \(B\). Assume their terms are as in [the Fourier calculation](FOURIER_LEVELS.md), before restriction, with **all levels in a single fixed interval \([-J,J]\)** and \(\delta\to0\). Allow unbounded ranks. Assume their restrictions to the fourfold are monads with middle cohomology of rank five and character \(5+bZ|_X\), \(b>0\) fixed. Require a perfect lift of the complex over **one** of the six-coordinate formal branches. Then eventually
\[
                   \sum_j(j^2 r_j+2j d_j)\ \ge\ 8b ,                           \tag{1}
\]
and each level satisfies the stronger sign test (2) of the Fourier calculation. Here \(r_j\) is the signed rank and \(d_j\) the normalized degree of the corrected first character as in (3) of that proof. There is **no hypothesis on the output slopes**. The result rules out every such sequence built from the [33-push identity](SMALL_PUSH.md) with arbitrary changes to the twists, including auxiliary polar terms, if the corrected blocks have first class zero and second class proportional to \(Z\). Indeed these conditions and the prescribed second character force \(\sum_j j^2 r_j=0\).

As in [the two halves test](HALVES.md), it suffices instead to have a lift of the output over one branch and the self-Ext comparison for the central complex. In particular if the width of all levels plus \(2\delta\) is strictly below \(t\), the maps and product need only be specified on the fourfold with the given ambient terms. The comparison holds by the negative Koszul calculation. If the ambient terms themselves are built by filtered extensions on \(X\), under this same width condition they extend as well by the Hom and first Ext isomorphisms. The branch may depend on the member of the sequence.

Here is why a nearby period can be used even if the Gaussian output is arbitrarily unstable. We first bound the slopes on the ambient variety at the moving periods. We then recover the graded objects from the moving complex itself. The initial maps and the presentation by shifted pushes need not deform separately.

## Slopes at a very general point of the branch

Fix one member and take an analytic lift of \(P\) through its given center as in [the branch argument](HALVES.md). With a formal lift this uses [Lieblich's atlas and Artin approximation](TRANSFORM.md). The negative self-Ext condition follows from the complex being a bundle away from a set of codimension at least five and from its endomorphism complex starting in degree minus two. Write \(P_z\) for the resulting complexes, where \(z=0\) is the Gaussian center. Shrink if necessary so the complexes are of Tor amplitude \([-1,1]\), and each is a bundle off a closed set of codimension at least five. These are open conditions by the residue fiber test and properness. The reflexive extension \(F_z\) of that bundle has the same first four characters as \(P_z\) since the deleted sets have codimension at least five. In particular its determinant class is zero and its second character is \(bZ\) in the marking.

At a very general nearby period the [divisor computation](SIXTH_DEGREE.md) gives \(m\theta+n h\) for every integral divisor class, with \(h\) the involution class of the omitted direction and \(m,n\) integral. For each saturated positive-degree subsheaf of rank \(a=1,2,3,4\), use its determinant if \(a\le2\), and the determinant of the dual quotient otherwise. We obtain a determinant class of slope coefficient \(m>0\) and a section in degree zero of
\[
          \Lambda^k P'_z\otimes L^{-1},\qquad
        k=\min(a,5-a),\qquad P'_z=P_z\ \text{or}\ P_z^\vee,
                      \qquad c_1(L)=m\theta+n h .                     \tag{2}
\]
The extension to the whole complex uses the local cohomology bound \(5-k\) exactly as in [the two halves test](HALVES.md).

In a sufficiently small neighborhood of this particular center all such sections at very general periods satisfy
\[
                            m+|n|\le k(J+1/4).                         \tag{3}
\]
Otherwise choose a sequence approaching the center. For this one complex the degrees \(m+|n|\) are bounded even before (3), by the moving test curves on the two eight-dimensional halves in [the section argument](HALVES.md). The dual exterior bundles become generated on those curves after a sufficiently large fixed twist in a neighborhood of the chosen curves and the period. Nearby translates cover an open subset, and the determinant has degree coefficient \(m+|n|\) on one of the two halves. Thus after passing to fixed integers and a limiting flat twist by properness of the dual torus, upper semicontinuity gives a section at the Gaussian point. But there, in every term of the \(k\)-fold tensor, the polar exponent on that half is strictly negative after subtracting \(m+|n|\), even with the \(k\delta\) error. The common cover calculation gives cohomology only in degrees at least eight. The tensor starts in degree \(-k\), so cannot have degree-zero cohomology, and neither can its exterior summand. This proves (3). Neighborhoods throughout the proof can depend on the individual complex. The numerical bound does not.

In units of \(\theta\), every proper subsheaf has degree at most \(2(J+1/4)\) and by duality the minimum slope is at least \(-2(J+1/4)\). Equivalently use complements in rank five for the lower bound. In particular the spread is bounded uniformly, including in the semistable case.

## A bounded family after restriction

At each such nearby period choose a very general fourfold \(Y\) cut by twelve members of the same fixed very ample power \(H=\Theta^a\), for instance \(a=3\). These are auxiliary tests on the moving torus, unrelated to the chosen central equations of \(X\). They miss the nonbundle locus by its dimension. Thus \(P_z|_Y=F_z|_Y\) is a bundle. Its Hilbert polynomial is fixed, since on \(B\) the first two characters are fixed, the third has zero pairing with \(\theta^{13}\) and the fourth has zero pairing with \(\theta^{12}\), by restriction to \(X\) and constancy in the marking.

For clarity, normalize slopes at all successive restrictions by \(\int_B H^{16}\), using \(H\). Let \(s_l\) be the slope spread after \(l\) cuts. Then
\[
     s_0\le4(J+1/4)/a,\quad
     s_{l+1}^2\le5 s_l^2+2D/5,\quad
                D=\frac{\Delta(F_z)H^{14}}{\int H^{16}}=16b/a^2 .
\]
This is the one-step inequality in the proof of [Langer's Addendum, Theorem 4.1 prime](https://annals.math.princeton.edu/wp-content/uploads/annals-v160-n3-p10.pdf#page=3), as in [the restriction estimate](VANISHING.md). Apply it to the torsion-free reflexive sheaf, with successive very general sections. Thus \(s_{12}\) is bounded and so is the maximal slope on \(Y\). By [the boundedness theorem used for the curve test](CURVE.md), these bundles lie in a bounded family, uniform over the finite type family of polarized abelian varieties with such smooth cuts. One can work on a level cover with a choice of polarization line. In particular the bound is independent of the original presentation and of its central slopes.

## Recovering the pieces before restricting

We use the cohomological gap in [the Fourier proof](FOURIER_LEVELS.md) also to define the **nearby** pieces. Work on the multiplication by two cover. All the functors here use the moving abelian varieties and their normalized Poincare lines. Start with \(K_{J,z}=[2]^*P_z\). Proceed downwards. At step \(j\), put
\[
 \begin{split}
    D_{j,z}&=K_{j,z}\otimes\Theta^{2-4j},\\
    G_{j,z}&=\Phi^{-1}\tau_{\le1}\Phi(D_{j,z}),\\
    K_{j-1,z}&=\operatorname{Cone}
         (G_{j,z}\otimes\Theta^{4j-2}\longrightarrow K_{j,z}) .
 \end{split}                                                          \tag{4}
\]
The map is the natural truncation map followed by inversion and untwisting. The inverse transform uses the shift and inversion of [Mukai, Theorem 2.2](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/BDBEBAC584BE15236C2D62C383A34245/S002776300001922Xa.pdf/duality-between-dx-and-with-its-application-to-picard-sheaves.pdf#page=4). These functors work relatively by the same kernel calculation, or over a local period chart where the extra line from the base is trivial.

At the center \(K_{j,0}\) is the pullback of the complex through level \(j\), after removing the higher subcomplex. Indeed at the indicated twist the top graded piece has transformed fibers in degrees \([-1,1]\), and all lower pieces in \([15,17]\). The canonical truncation gives precisely the top map by functoriality. Thus \(G_{j,0}=[2]^*P_j\otimes\Theta^2\) in the notation of the Fourier proof.

This construction commutes with passing to nearby fibers after shrinking. For each step the vanishing in degrees 2 through 14 on all derived residue fibers of the transform persists by properness of the dual variety and openness of the Tor amplitude bounds in those degrees. More explicitly one uses the open condition of exactness in the indicated degrees on finite free complexes at every point. By canceling units locally, the transformed family splits near each point into two free complexes separated by the gap. The indicated truncation is therefore perfect, commutes with base change and gives the same map as ordinary truncation on the fibers. The cones are defined relatively, so this applies inductively. The number of levels is finite. No smoothness of a moduli space of individual arrows is used.

We can now bound \(G_{j,z}\) at very general nearby periods. In forming the truncated transform in (4) one can replace \(D_{j,z}\) by its restriction pushed forward from \([2]^{-1}Y\). At the center, after tensoring by any flat line and by \(\Theta^{-4la}\), \(1\le l\le12\), the cohomology of \(D_{j,0}\) starts in degree 15. This is the same negative test, since the largest term exponent is 2 with error at most \(4\delta\). It persists nearby by the same openness for all flat twists. Thus the cone of restriction has cohomology after transformation starting at \(15-12=3\), by the Koszul resolution. This holds for every smooth choice of the indicated cuts at that period.

Initially \(K_{J,z}|_{[2]^{-1}Y}\) is bounded by the preceding slope argument and fixed pullback. The replacement just proved bounds \(G_{J,z}\) by (4) and the boundedness operations of [the Fourier calculation](FOURIER_LEVELS.md). The restricted cone then bounds the next restricted \(K\). Descending proves boundedness of **all** the nearby complexes \(G_{j,z}\) across the sequence. This step needs only \(\delta<1/4\).

## Keeping the signs at the center

For the bounded family \(U_{j,z}=G_{j,z}\otimes\Theta^{-2}\), choose a uniform \(n\) for generation and vanishing on the cohomology sheaves of the transforms and their derived duals, as in [the two test twists](FOURIER_LEVELS.md). For all sufficiently late members \(4\delta<1/n\), where the four accounts for the multiplication by two cover. The two tests by \(\widehat\Theta^{\pm n}\) on the transform of \(U_{j,0}=[2]^*P_j\) have cohomology only in degrees 15 through 17 by the computation there. Both tests persist nearby by upper semicontinuity, now for this fixed \(n\). Shrink separately for each member, then choose very general points tending to its center. All the preceding bounds still apply.

Thus the transform of \(U_{j,z}\) has support of dimension at most two, and the degree-fourteen character is minus an effective surface. Therefore \(\operatorname{ch}_i(U_{j,z})=0\) for \(i>2\) and \(T(\operatorname{ch}_2(U_{j,z}))\succeq0\) in unitary coordinates. Passing to the center preserves this sign by continuity of the polarized Hermitian form and of the cohomology identification. The characters of (4) vary flatly because these are actual perfect families there. The multiplication pullback multiplies the second character by 16, so the same sign holds for \(P_j\). Summation proves (1).

[Check 186](receipts/186_fourier_branch.json) tests the two truncations, the restriction bound after twelve steps and the sign example including a missed cover factor. The lift over a whole branch, or the indicated substitute, matters. This is not an exclusion for arbitrary unbounded output and a central complex of unknown deformation behavior.
