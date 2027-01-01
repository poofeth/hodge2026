# One bundle of rank five with the whole class fixed

There is a uniform rank improvement for the [compatible integral classes](TOWER.md). It works at every level on the same fixed family of fourfolds. The integer \(b\) stays fixed.

* On the fourfold over each joined base \(S_h\), one bundle \(V\) of rank **five** represents \(5+y_h|_X\) exactly in integral algebraic \(K_0\). Its determinant is trivial and all coefficients of its central Hilbert polynomial are fixed.
* On the abelian scheme the same argument gives rank **17** and class \(17+y_h\). In particular the full central character is \(17+bZ\). The rank-17 [separated construction](SEPARATED.md) fixed only the character through degree two.
* For either choice, the deformation problem of the resulting bundle has the same formal smoothness test as that of the two original bundles on the same variety. This comparison permits arbitrary deformations of the summands. On the fourfold one then obtains a four by four determinant as before.

The construction still has an unbounded parameter. The highest positive line maps nontrivially into the result and survives deformation. Fixing the rank and even the full central class has not given a single bundle across the entire tower.

## A general rank formula

Let \(Y\) be projective and flat over a Noetherian local base with algebraically closed residue field of characteristic zero, with smooth integral central fiber of dimension \(d\ge3\). Let \(H\) be relatively very ample and write \((j)\) for the twist by \(H^j\). Suppose
\[
              y=[D_+]-[D_-],\qquad
                 \operatorname{rk}D_+=\operatorname{rk}D_-=s\ge1 .
\]
Such a presentation exists for the rank-zero classes here by the ample line, padding both sides if necessary. We produce
\[
                0\longrightarrow T\longrightarrow E
                  \longrightarrow V\longrightarrow0,\qquad
                [V]=d+1+y .                                           \tag{1}
\]
A positive sign in a list of terms means membership in \(E\), a negative sign membership in \(T\). The powers on the list are distinct integers, multiplied at the end by the same sufficiently large positive integer \(a\). Use \(X=[H^{-a}]\) in the class computations of this section.

For **any** \(d+1\) positive integers \(b_i\),
\[
                           \prod_i(1-X^{b_i})=0                        \tag{2}
\]
in \(K_0(Y)\). Choose sections of the corresponding positive powers with no common zero on the central fiber. For example take powers of \(d+1\) general hyperplane sections, lifted using the relative embedding. A closed common zero locus would map onto a closed subset of the local base, which if nonempty would include its closed point. Thus these sections have no common zero anywhere. Their Koszul resolution proves (2). In particular this is an identity on the entire scheme including its nilpotents.

Use
\[
 p=d+s,\qquad q=2p-d-1,\qquad m=2^d-1,\qquad l=2^{d+1}-1 .
\]
The first terms are \(D_-\) in \(T\) at zero, and one copy of \(D_+(-ia)\) for \(1\le i\le l\), with sign \((-1)^{\operatorname{popcount}(i)+1}\). Here \(\operatorname{popcount}\) counts ones in the binary expansion. This gives \(y\) by (2) with powers \(1,2,\ldots,2^d\) in geometric progression. The one source at zero and all the copies just listed have net rank zero.

For the remaining terms we need a signed list of **lines** of total class \(d+1\). Start with that integer and add \(q\) copies of zero from (2). Put
\[
 w=p+l+s,\qquad B_j=(2w+1)(m q+j),\qquad
                 F_j=\prod_{v=0}^{d-1}(1-X^{2^v B_j}) .
\]
The line polynomial to expand is
\[
 (d+1)+\sum_{j=1}^{p}(X^{-j}-1)F_j
             +\sum_{j=p+1}^{q}(1-X^{l+j-p})F_j .                       \tag{3}
\]
Each added term is zero, in the first sum after factoring out \(X^{-j}\). The constant term cancels by \(d+1-p+(q-p)=0\). In decreasing order of twist the line terms have the following structure.

1. There are \(p\) target lines of exponents \(p,p-1,\ldots,1\), all measured before the multiplier \(a\).
2. After the unknown bundle terms there are \(q-p=s-1\) source lines with exponents \(-l-1,\ldots,-l-(s-1)\).
3. Each remaining pair has opposite signs and lies within distance \(w\) of one exponent \(-t B_j\) for \(1\le t\le m\). These pairs are disjoint and past all previous terms. Indeed successive centers with fixed \(t\) differ by at least \(2w+1\). Even before this factor, \((t+1)(mq+1)-t(mq+q)>0\) for \(t<m\).

Thus no two entries on the list have equal twist, including the unknown bundle entries. All polar terms in (3) together give exactly \(d+1\) as required.

## Surjectivity of the rank test

Read the whole list in decreasing order of twist. The running difference of target rank minus source rank at every **source** entry, after counting it, is at least \(d\). Indeed it is \(p-s=d\) at the first such entry. Through the \(D_+\) entries the difference is
\[
                p-s\sum_{i=0}^k(-1)^{\operatorname{popcount}(i)}
\]
after exponent \(-k\). This is at least \(p-s\), by pairing even numbers with their immediate odd successors. After the last such entry it is \(p\). The next \(s-1\) lines bring it down to \(d+1\). The final pairs change the running difference by at most one and then return it to \(d+1\).

Choose a general map \(T\to E\) with each source mapping to all targets of strictly larger twist. For sufficiently large \(a\) every allowed block admits arbitrary evaluations at any given central point, by generation and base change. Fix the last nonzero source block of a possible kernel vector at that point. Let the cumulative source rank there be \(j\), and the preceding target rank \(k\). The vector up to scale has at most \(j-1\) parameters. Killing it imposes \(k\) independent conditions, by varying the maps from its last nonzero block. Thus bad maps at this point have codimension at least
\[
                                k-j+1\ge d+1 .
\]
Taking the union over the central fiber still leaves good maps. They give everywhere injective maps of bundles with locally free cokernel on the central fiber. The same holds over the entire base by properness as above. This proves (1). It explains why simply putting all the positive twists on one side of the map would miss the required class cancellation.

For instance on a fourfold with \(s=17\) the two ranks are 843 and 848. The largest exponent is 21 and the smallest is \(-1\,234\,367\), in units of \(a\). These are illustrative choices, with no optimization of twisting degree. The rank calculations in dimension 16 use formulas for the disjoint pairs without storing their full expansion.

## Which deformations still have to lift

Fix the construction at one center, allowing polarized deformations of the underlying variety with \(H\) fixed relatively. We compare deformations as bundles, allowing the determinants to move. The trace adjustment for a prescribed determinant uses a root on the infinitesimal Picard kernel as in [the one-bundle proof](ONE_BUNDLE.md). For the families here the Picard varieties of the abelian variety and of the fourfold are smooth over the period family.

The first and second Ext groups between any two **different entries** in either order vanish on the central fiber. For positive twist differences this is Serre vanishing, and for negative differences it is duality since \(d\ge3\). In particular \(\operatorname{Ext}^{1,2}(E,T)=0\), with the notation meaning both groups separately. Thus a deformation of the quotient \(V\) recovers its presentation across small extensions, with any specified smaller presentation retained. This is the third lifting rule of [the separated argument](SEPARATED.md). More explicitly a local infinitesimal change of the middle term retaining the quotient factors from \(E\) to \(T\). The triple errors and overlap ambiguities take values in \(\mathcal Hom(E,T)\) in degrees two and one. Conversely the matrix lifts with the two bundles, by \(\operatorname{Ext}^1(T,E)=0\).

Within each of \(E,T\), the distinct entries still split in deformations. Their cross first Ext vanishes, so one can remove the off-diagonal overlap errors at every step. All the line entries deform freely, and each remaining entry is a copy of \(D_+\) or \(D_-\) up to its twist. Different copies of \(D_+\) can now move independently. This does not change the answer to either of two questions.

* For existence over a given Artin period base or of a formal section, one may duplicate a single chosen lift, and in the other direction one may take any one copy.
* For formal smoothness, any prescribed smaller tuple can be lifted if the original pair problem is smooth. Pair each copy with the smaller \(D_-\), lift, and keep just one of the resulting \(D_-\) lifts. Conversely one can repeat any given smaller \(D_+\) and extract the requested pair from a lift of the tuple.

This proves the comparison. To compare a fourfold construction with deformations of the original bundles upstairs, one may choose the fourfold sufficiently high after the pair is fixed, as in [the restriction argument](PERSISTENCE.md). The class and rank formula (1) itself uses no such dependence of the fourfold on the order.

There is still a positive subsheaf. The line \(H^{pa}\) in \(E\) cannot map to zero in \(V\), since \(\operatorname{Hom}(H^{pa},T)=0\). Its nonzero map is an injection as a sheaf on the integral central fiber. The same reasoning holds locally after deformation with this line allowed to vary by a flat twist, by the preceding recovery of the separated terms. In particular the presentation is unstable for \(c_1(V)=0\). On the fourfold any generating twist \(V\otimes H^b\) must satisfy \(4b\ge pa\), by wedging that line with four sections independent modulo its image. This is why fixed rank alone has not supplied the needed uniform bound.

## Effect on the determinant

On \(Y=X\) in the seven-parameter family with the same twelve cuts of class \(t\theta\), the central rank-five polynomial in units of the principal polarization is
\[
 P_{5,b}(z)=\sum_{j=0}^{12}(-1)^j\binom{12}{j}
               \left(5(z-jt)^{16}-384 b(z-jt)^{14}\right).
\]
This is Riemann-Roch and the Koszul resolution as in [the fixed polynomial proof](FIXED.md). Here \(b\) denotes the common class multiplier again. For one chosen order, twist the bundle sufficiently high and quotient by one flat line before using four distinct flat sources. The same proof as [the four by four reduction](ONE_BUNDLE.md) gives a transverse determinant, with the same nonzero primitive pairing from its second character. Its relative equisingular lifting test therefore uses the original pair on \(X\). It has the joined jet at the chosen order. The family with that jet is obtained with a single fixed matrix, while the matrices chosen at different orders can change.

[Check 121](verify_121_interleave.py) expands seven examples and tests all powers through dimension \(d\) as well as integral binomial coefficients, the running ranks, the separation of twists and the polynomial. One test moves the last twist without changing any running rank. Its class is wrong. Other tests change the first rank or destroy disjointness. The geometric equality in integral \(K_0\) uses (2), not just the numerical moments.
