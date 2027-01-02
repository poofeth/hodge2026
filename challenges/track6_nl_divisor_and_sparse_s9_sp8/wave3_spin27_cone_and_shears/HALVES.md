# Two halves of the Gaussian torus test a fourfold monad

Let \(B\) be the marked Gaussian sixteenfold with principal polarization \(\theta\) and \(X\) a smooth intersection of twelve divisors of class \(t\theta\), \(t>0\). Let \(V\) be a rank-five bundle on \(X\) of character \(5+bZ|_X,\ b>0\), lifting over one of the [joined bases](TOWER.md). In fact we need just one six-dimensional formal branch for the following test. Omit coordinate \(j\), and put
\[
                        h_j=h_{i g_j}.
\]
Here the words \(g_j\) and the divisor convention are those of [the trace proof](TRACE_BOUND.md). The two eigenspaces of the corresponding polarized involution on \(B\) give abelian subvarieties \(B_+,B_-\) of dimension eight. On these halves \(h_j\) restricts to \(\theta,-\theta\) respectively.

Suppose there is a perfect complex \(P\) of Tor amplitude in \([-1,1]\) on \(B\), with \(L\iota^*P=V\), \(\iota:X\hookrightarrow B\). Require restriction to be an isomorphism on self-Ext in degrees at most one and injective in degree two. Then there are
\[
          P'=P\ \text{or}\ P^\vee,\qquad k=1\ \text{or}\ 2,
          \qquad m,n\in\mathbb Z,\quad m\ge1
\]
and a line \(L\) of class \(m\theta+n h_j\) with
\[
                   \mathbb H^0(B,\Lambda^k P'\otimes L^{-1})\ne0 .      \tag{1}
\]
Use derived exterior powers, the alternating direct summands of tensor powers with the complex signs. In particular for **one** of the halves and a general translate of any fixed smooth integral curve \(T\) of that half, there is a nonzero section of
\[
                   \Lambda^k P'|_T\otimes\Theta^{-1}|_T\otimes Q ,
                                                                         \tag{2}
\]
for some flat twist \(Q\). Here \(\Theta\) represents the polarization. The restriction to such a translate is an ordinary bundle. The same holds for a general translate of a smooth integral subvariety of the half of any dimension one to four. Each of the seven branches gives the test with its own \(j\).

## When the test applies to a monad

Consider a three-term monad on \(X\), with terms restrictions of bundles \(A,E,C\) on \(B\), and cohomology \(V\) in the middle. A sufficient condition, with arbitrary ranks, is
\[
             H^q(B,U^\vee\otimes W(-lt\theta))=0\qquad
         (U,W\in\{A,E,C\},\ 1\le l\le12,\ 0\le q<16).                 \tag{3}
\]
Allow the actual line twists in the Koszul complex if the cuts have different flat parts. For Hom bundles the cone of restriction has cohomology only in degrees at least \(16-12=4\). Thus the two maps each extend uniquely to \(B\) and their product is zero there by injectivity for the outside pair. Use this complex for \(P\). For its derived endomorphisms the bound for the cone is at least \(4-2=2\), since the two extreme degrees differ by two. This gives the required Ext comparison. The terms and maps used for this construction need be given only at the center.

## From the fourfold to a six-dimensional family

Restrict the given lift of \(V\) to the six-dimensional formal branch. The obstruction and torsor comparison of [the short complex proof](TRANSFORM_TWISTS.md) lifts \(P\) through every order of that branch with its restriction identified with the given lift. In detail, the central second self-Ext maps injectively, so the obstruction above is zero. The first self-Ext maps onto the group below, so the lift can be adjusted. These are the natural small-extension maps in [Lieblich, Theorem 3.1.1](https://arxiv.org/pdf/math/0502198#page=12). The negative self-Ext groups vanish by comparison with \(V\). As at the end of [the transform proof](TRANSFORM.md), pass to a smooth atlas of [Lieblich's stack, Theorem 4.2.1](https://arxiv.org/pdf/math/0502198#page=25) and use analytic Artin approximation through order zero. We obtain an analytic family of complexes over that six-dimensional graph with the specified central member \(P\). The later argument uses only this central member and the fixed period map.

At the center the nonbundle locus is closed and misses \(X\), by the derived residue fiber test. Every closed subvariety of dimension at least twelve meets the twelve ample cuts. Thus the complex agrees with a bundle off a set of codimension at least five. This condition persists nearby by properness and upper semicontinuity. The rank is five. By weak Lefschetz, restriction from \(B\) is injective in degrees two and four, so the first two characters are \(0,bZ\). The vanishing of the fourth character on \(X\) gives
\[
                   t^{12}\int_B\operatorname{ch}_4(P)\theta^{12}=0 .
\]
These are constant marked data. By [the positive fourth-degree bound](SIXTH_DEGREE.md) the reflexive hull on a full measure set of nearby periods is unstable.

## Recovering a section at the center

At a very general such period take a positive-slope saturated subsheaf of the reflexive hull of rank \(a\), \(1\le a\le4\). If \(a\le2\), use its determinant. Otherwise take the dual of the quotient and its determinant. This gives a nonzero section as in (1) on the bundle locus, with \(k=\min(a,5-a)\), extending across codimension two there. The determinant in the dual case has the same first class since the total first class is zero. The [divisor calculation](SIXTH_DEGREE.md) gives \(m\theta+n h_j\) with \(m>0\). Both coefficients are integers. Indeed transport the integral class back to the product of Gaussian elliptic curves. Its Hermitian matrix has Gaussian integral entries by testing the alternating form on the real and imaginary lattice axes. The diagonal reads \(m\) and a pure imaginary entry reads \(\pm i n\). In particular
\[
                    \lambda=\max(m+n,m-n)=m+|n|\ge1 .                \tag{4}
\]
The section gives an element of hypercohomology on the whole torus. For a complex of bundles starting in degree \(-k\) the local cohomology along a set of codimension at least five starts in degree \(5-k\ge3\), by depth on the smooth ambient space. Thus restriction on degree zero is an isomorphism. This argument applies also at the center.

Here is a way to bound the possible pairs \(m,n\) locally before passing to the center. The polarized involution is rational, integral in the given marking, and remains holomorphic since \(h_j\) and \(\theta\) remain of Hodge type. The halves consequently vary in families, using the two fixed rational sublattices and their induced varying complex structures. On each half take a smooth complete intersection curve from sufficiently high polar powers. Translate by a general point of the ambient torus to miss the central nonbundle locus. Such curves move to nearby periods. One can extend the polar lines by the relative exponential sequence and the sections by vanishing of higher cohomology for positive lines. For the line extension, the map of the constant integral class to \(R^2\pi_*\mathcal O\) vanishes by type on each fiber. The latter sheaf is locally free with base change by the constant cohomology dimensions on tori. Exactness of the relative exponential sequence gives the local extension.

On these curves and all sufficiently close translations and periods the duals of the four bundles \(\Lambda^k P'\) are generated after a fixed large twist by \(\Theta^d\). Indeed choose generation and vanishing of first cohomology at the two initial curves, and use openness. A nonzero section on the good locus stays nonzero on some such translate, since the translates cover an open set. Choose the half giving \(\lambda\). This gives a map of a line of degree \(\lambda\deg\Theta\) into a sum of lines of degrees \(d\deg\Theta\) on a curve. Hence \(\lambda\le d\). This bound can depend on the given central complex.

Take a sequence of the unstable periods approaching the center. Pass to fixed \(k,P'\) and fixed integers \(m,n\) by the bound. The class of \(L\) extends over the period neighborhood by the same exponential sequence. All other representatives differ by a point of the proper relative dual torus. Take a limiting flat twist and use upper semicontinuity of degree-zero hypercohomology for the perfect complex. Locally it follows by taking ranks in a finite complex of free modules for the direct image. This proves (1). The resulting central class is nonzero on the good locus by the local cohomology argument.

Restrict it to a general translate as in (2), choosing the half giving (4). Positive-dimensional choices through dimension four miss the nonbundle locus by translation and the dimension bound. The line has class \(\lambda\theta\) there. For \(\lambda>1\) multiply by a nonzero section of a line of class \((\lambda-1)\theta\), choosing a flat twist if needed. Such a section can be taken by restricting a translated polar power, which is nonzero on the chosen subvariety for general translation. This proves (2).

[Check 170](receipts/170_halves.json) verifies the integral eigenspace calculation, all restriction and support degree bounds and the rank choices. Its controls include a missed quadratic product, a wider complex and false use of just one prescribed half.
