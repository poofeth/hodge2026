# Shifting the two outside terms of a monad

Let \(A\to E\to C\) be a complex on the central sixteenfold, a monad upon restriction to \(X\) with rank-five cohomology \(V\) of character \(5+bZ|_X,\ b>0\). Require either of the following.

* The complex itself deforms as a perfect complex over one six-dimensional formal branch.
* \(V\) lifts on that branch and the self-Ext comparison of [the determinant test](HALVES.md) holds. For example the width condition below suffices, and in that case the maps and product need only be given on \(X\).

Thus the ambient section (1) of that test is available. In the first case use its proof starting with the given formal deformation. For the Artin step negative self-Ext still vanishes even without comparison. The derived Hom complex starts in degree \(-2\), has no negative cohomology as a sheaf on the good locus, and the nonbundle locus has codimension at least five. Local cohomology of this complex on the latter starts in degree three. Therefore its global hypercohomology vanishes in negative degrees.

Take a number \(d\ge0\). Suppose that on a common multiplication cover \([l]\) the four bundles
\[
                          A,\quad E,\quad E^\vee,\quad C^\vee
\]
have coresolutions as in [the multiplication argument](SMALL_PUSH.md) with exponents at most \(l^2 d\) in degrees zero through fifteen. One may take extensions and direct summands of such bundles since only the resulting cohomology vanishings are needed. In particular one may use arbitrarily negative polar shifts on \(A\) and arbitrarily positive ones on \(C\) when the complex lifts upstairs. There is no bound on their ranks.

**The determinant in (1) of the test necessarily satisfies**
\[
                           1\le m+|n|\le kd,\qquad k\in\{1,2\}.        \tag{1}
\]
In particular \(d\ge1/2\). This persists even if the degree-zero term \(A\otimes C\) of the derived exterior square has many positive sections. Moreover if \(4d-2<t\),
\[
                   \mu_{\max}(V)\ge
                 \begin{cases} 1/3&d<1,\\ 1/4&d\ge1 .\end{cases}     \tag{2}
\]
Here degrees are normalized by \(\theta^4\) on \(X\). All inequalities concern the output at the center. They need no bound on section dimensions.

For a shifted push \(\Theta^s\otimes [a]_*D\) one can use \(s+c(D)/a^2\) for the upper exponent divided by \(l^2\) and \(s-c(D)/a^2\) for the lower one, by the construction in [the interpolation proof](SMALL_PUSH.md). The negative of a lower bound is an upper bound for the dual. If the largest upper bound over *all* terms minus the smallest lower bound is strictly less than \(t\), the pairwise vanishing (3) of [the determinant test](HALVES.md) follows by tensoring on a common cover. This is the indicated width condition.

## Why the target does not enter (1)

Use first the complex \(P=[A\to E\to C]\). For \(P^\vee\) replace \((A,E,C)\) by \((C^\vee,E^\vee,A^\vee)\) throughout. In the original test the line \(L\) has larger coefficient \(\lambda=m+|n|\) on one half. Suppose \(\lambda>kd\). For \(k=1\), \(A\) and \(E\) twisted by \(L^{-1}\) have no cohomology below degree eight, by negative degree on that half and the coresolution argument. Thus degree zero of the total complex vanishes.

For \(k=2\), the terms of the alternating summand of \(P\otimes P\) through degree zero are
\[
        \operatorname{Sym}^2 A\ \longrightarrow\ A\otimes E\
                \longrightarrow\ \Lambda^2 E\oplus (A\otimes C).
\]
After the twist, every displayed summand except the last one has cohomology only in degrees at least eight, by the same reasoning for two factors. In total degree zero only sections of \(A\otimes C\otimes L^{-1}\) can survive on the first page of the spectral sequence taking sheaf cohomology first. The component of their next map to \(E\otimes C\otimes L^{-1}\) is \(\alpha\otimes1\) up to sign, where \(\alpha:A\to E\). This is injective on global sections by generic injectivity. Thus no class survives the first differential. This proves (1) in both orientations. It is essential that these are complexes, including the actual product-zero equation.

## The section on the fourfold

Let \(I_X\) be the ideal of the twelve cuts. Repeat the last argument with each term tensored by \(I_X\otimes L^{-1}\), now using the determinant supplied by (1). The smaller eigenvalue of its coefficient matrix satisfies
\[
                            m-|n|\ge 2-kd .
\]
In the ideal resolution the powers \(-st\theta\), \(1\le s\le12\), occur in degrees \(1-s\). For each controlled term in the preceding argument, the degree coefficient on **both** halves after twisting by \(-st\theta-L\) is at most
\[
                           kd-st-(2-kd)<0 .
\]
Consequently its cohomology after tensoring by \(I_X\otimes L^{-1}\) starts in degree \(16-11=5\). In the uncontrolled term the map on sections stays injective, since \(I_X\) is torsion-free. Hence \(\mathbb H^0\) with the ideal vanishes and the original section restricts nontrivially to \(X\). The complex there is the bundle \(V\) in degree zero. Denote by \(V'\) either \(V\) or \(V^\vee\) in the given orientation.

The degree of \(L|_X\) in our units is \(m\). For \(k=1\) the section gives a subsheaf of \(V'\) of degree at least one. In the dual case its annihilator in \(V\) has rank four and degree at least one. For \(k=2\) the generic alternating rank of the section is two or four. Rank two gives a rational plane whose saturation has determinant of degree at least \(m\), by the induced nonzero map on determinant lines away from codimension two. This gives \(\mu_{\max}(V)\ge1/2\) in the original orientation and at least \(1/3\) in the dual orientation by taking the annihilator. In rank four, wedge the section with itself to get a nonzero map from \(L^2|_X\) to \(\Lambda^4 V'=(V')^\vee\otimes\det V'\). This gives at least \(1/2\) in both orientations. If \(d<1\), (1) only allows \(k=2,\ m=1,\ n=0\). This proves (2).

[Check 172](receipts/172_end_terms.json) constructs the alternating complex with the odd symmetric squares, checks the injection in the uncontrolled term and tests the thresholds with both orientations. The strict width condition concerns extension of the maps. The strict bound \(4d-2<t\) concerns restriction of the section. Neither is needed for (1) when the ambient complex already lifts.
