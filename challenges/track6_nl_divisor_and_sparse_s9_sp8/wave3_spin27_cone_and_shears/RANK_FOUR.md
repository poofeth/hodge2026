# One large determinant is allowed

Fix the fourfold, the joined bases \(S_h\), the classes \(y_h|_X\) of [the compatible tower](TOWER.md), and \(H=e\theta\) very ample. Use twists by \(H\), and measure degrees against \(H^3/H^4\). Write \(y\) for the class at the order in question. The following existence statements are equivalent over an unbounded set of orders.

1. There are rank-five bundles of exact integral class \(5+y\) whose central maximal slopes are bounded.
2. There are positive integers \(u\to\infty\) and rank-four bundles \(F\) of exact integral class
\[
                             [F]=5+y-[H^{-u}]
\]
on the joined fourfolds, with **one fixed \(k\ge0\)** such that \(F(k)\) is generated on the central fiber.

In the second assertion neither generator sections on the joined base nor an upper bound on \(u\) is required. In particular \(\det F=H^u\) can grow without limit. For \(b>0\) the test cannot hold with \(k=0\). The equivalence also works if one only asks for the central cohomological characters on both sides. It does not establish existence for the nonzero primitive class.

## From five to four

By [boundedness](CURVE.md) the given rank-five bundles have one common generating twist at the center. Choose any sufficiently large \(u\). A general central section of the rank-five bundle twisted by \(u\) is nowhere zero by dimension. It lifts over the joined scheme by relative cohomology and base change, since the central higher cohomology vanishes. It gives the subbundle \(H^{-u}\) by properness. Its quotient is the desired \(F\) with the same generating twist.

## A large line in the opposite kernel

Conversely work first at the center. Choose eight generating sections of \(F(k)\) as in [the degree argument](DEGREE.md), and dualize their kernel. We obtain
\[
                    0\to F^\vee(-k)\to\mathcal O^8\to D\to0.          \tag{1}
\]
Here \(D\) is generated of rank four. Its slopes are nonnegative, since its last torsion-free slope quotient is generated. Write \(\gamma(D)=\int\operatorname{ch}_2(D)H^2/H^4\). From the class and the value of \(\theta^2Z\),
\[
       c_1(D)=(u+4k)H,\qquad
       2\gamma(D)=(u-k)^2-5k^2+\frac{16b}{5e^2}.
\]
If \(s\) is the maximal slope, [Bogomolov's inequality on the slope factors](DEFECT.md) gives
\[
  2\gamma(D)\le\sum_i\lambda_i^2\le s(u+4k),\qquad
       s\ge u-6k+\frac{20k^2+16b/(5e^2)}{u+4k}.                       \tag{2}
\]
For \(k=0,\ b>0\) this exceeds the sum of the slopes, proving the stated exclusion. Otherwise \(u>16k\) is enough to give a rank-one first slope subbundle off codimension two. As a sheaf it is a line \(L\) on the whole fourfold. Indeed a saturated subsheaf of a bundle with torsion-free quotient is reflexive, and a reflexive rank-one sheaf on a smooth variety is invertible. The map to \(D\) need not be injective on every fiber. The quotient \(Q=D/L\) is torsion-free, generated, of rank three and degree at most \(10k\).

## Why this quotient is bounded

Here is a direct argument for all such \(Q\), with no regularity assumptions. The line \(\det Q\) has a nonzero section from three generators independent at the generic point. Its possible numerical classes form a finite set. For instance, if \(J\) is any integral divisor class, \(nH\pm J\) are ample for large \(n\). Pairing these against an effective representative of \(c_1(Q)\) and \(H^2\) bounds \(|c_1(Q)JH^2|\) by \(10k n H^4\). Use a basis of the divisor lattice and the nondegenerate intersection form from Hodge index. Thus the determinant lines belong to finitely many translates of the Picard variety, allowing also the finite torsion in the component group.

Map \(Q\) into \((\det Q)^{28}\) by wedging with each pair of the eight generators. This is an injection of sheaves, by the generic test and torsion-freeness. Consequently \(Q\) is the image of a matrix from \(\mathcal O^8\) to that sum of lines. These matrices belong to a finite type family. One can stratify the parameter space of the determinant lines by the dimensions of their section spaces, then take the spaces of matrices. Stratify again by flatness of the cokernel, using generic flatness and Noetherian induction. On each stratum images and kernels commute with passage to the fibers. This proves boundedness of both \(Q\) and the kernel \(W\) of \(\mathcal O^8\to Q\).

By (1) the latter kernel fits in
\[
                        0\to F^\vee(-k)\to W\to L\to0.              \tag{3}
\]
It is a **bundle of rank five**, even where \(Q\) is singular, since it is an extension of two bundles. Its inclusion into \(\mathcal O^8\) need only be a sheaf injection.

## The exponent is exact

Put \(\ell=c_1(Q)\) and \(v=5kH-\ell\). Then \(c_1(L)=(u-k)H+v\). For the central character of \(W\) we get
\[
         \operatorname{ch}(W)=(5+bZ)e^{-kH}
                          + e^{(u-k)H+v}-e^{(u-k)H}.
\]
The second character of \(W\) ranges through a finite set by boundedness. The last two terms contribute
\[
                            (u-k)Hv+v^2/2
\]
in that degree. There are only finitely many \(v\), and \(Hv\ne0\) for \(v\ne0\) in rational cohomology by hard Lefschetz. Thus at all sufficiently large \(u\) the class \(v\) is zero. In this family \(H^2(X,\mathbb Z)\) is torsion-free. We obtain
\[
                   L=H^{u-k}\otimes P,\quad P\in\operatorname{Pic}^0(X),
       \qquad \operatorname{ch}(W(k))=5+bZ .
\]
The inclusion into \(\mathcal O^8\) gives \(\mu_{\max}(W(k))\le k\). Before the flat correction the dual therefore has maximal slope at most \(4k\).

## Lifting without the eight sections

Twist (3) by \(k\) and dualize. Put \(B=W(k)^\vee\), with the convention that the twist is taken before duality. The central presentation is
\[
            0\to H^{-u}\otimes P^{-1}\to B\to F\to0.                  \tag{4}
\]
The central \(B\)'s are bounded. For all sufficiently large \(u\) the Hom sheaf from \(B\) to the first line has vanishing cohomology in degrees one and two, uniformly in \(P\), by duality and Serre vanishing. Therefore a given deformation of \(F\) carries a lift of the entire presentation (4), with both \(B\) and the first line free to move. Concretely choose local frames of the surjections over the small extension. Keeping the specified quotient fixed means that changes of transition matrices have values in the Hom sheaf from the middle term to the kernel. The triple errors give the second cohomology class, and the ambiguity is in degree one. This is [the third lifting rule](SEPARATED.md). Iterate over the complete local base and use [Grothendieck existence](https://stacks.math.columbia.edu/tag/087V). The recovered first line can still be written \(H^{-u}\otimes P^{-1}\) with \(P\) restricting to the given flat line at the center.

On the joined scheme we now have
\[
                          [B]=5+y+[H^{-u}]([P^{-1}]-1).
\]
This is where equality of numerical characters alone would lose information. [The flat correction](FLAT_CORRECTION.md) absorbs the last term by a uniformly bounded presentation and applies a fixed rank-five compression. This proves the implication in integral K-theory. The bounded solution is obtained at the same orders, after discarding finitely many small exponents. No compatibility of the recovered bundles at different orders is claimed.

[Check 143](receipts/143_rank_four.json) compares the characters, the strict slope threshold, and the extra rank in the special fibers of the injection. Its planted slope list explains why generation of \(D\), or at least nonnegativity of its last slope, was used. [Check 142](receipts/142_flat.json) separately tests the integral correction.
