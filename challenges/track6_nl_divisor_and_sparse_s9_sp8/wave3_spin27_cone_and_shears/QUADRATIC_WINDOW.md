# The quadratic middle-cohomology cutoff is sharp

On the smooth fourfold with \(H=\Theta^e\) fix the full central character \(5+bZ|_X\) as before. Write \(M=\mu_{\max,H}(V)\) for any rank-five bundle of that character. There is a constant \(C\) depending only on the fixed geometry and character for which
\[
 \boxed{\quad |j|\ge C(1+M)^2
      \quad\Longrightarrow\quad H^2(X,V(j))=H^2(X,V^\vee(j))=0 .\quad} \tag{1}
\]
The exponent two cannot be decreased, even for the exact integral classes on the joined bases. Indeed [the monads](FIVE_SHARP.md) have \(M\le C'\sqrt p\), and [their profile](FIVE_PROFILE.md) is nonzero, for example at \(j=-p/16\) for large \(p\). The same holds for first cohomology on the negative half-line by [the earlier negative bound](DEFECT.md) and the nonsplit ends. The general middle cutoff in (1) improves [the fourth power](SIXTH_COST.md) and [the original fifth power](COHOMOLOGY_WINDOW.md).

Consequently the rank-five monads of the latter proof built from a **common twist polynomial** and two arbitrary bundles as there must satisfy
\[
                           u-l\le C_1(1+M)^2.                          \tag{2}
\]
In particular a width tending to infinity costs at least a constant times its square root in maximal slope. The examples proving sharpness of (1) do not have the extra common-polynomial assumption in (2). This does not establish sharpness of (2).

## From one flag to a projection

Use \(G=V\) and \(V^\vee\otimes K_X\) and the general flag of [the negative-twist calculation](VANISHING.md), with threefold \(Y\), surface \(S\), curve \(C\), and \(h=\int_X c_1(H)^4\). The bounds also apply with \(V,V^\vee\) interchanged since \(\mu_{\max}(V^\vee)\le4M\). A common upper bound on the absolute slopes of \(V,V^\vee\) on \(C\), normalized by \(h\), is
\[
               w=\left\lceil\sqrt{3125 M^2+992 b/(5e^2)}\right\rceil .
\]
Put \(\kappa=12t/e\) for the degree of \(K_X\) in these units. All slopes of \(G|_C\) are at most \(w+\kappa\), and those of its dual at most \(w\).

Choose four sections of \(H|_Y\) giving a finite projection \(\pi:Y\to\mathbb P^3\), using the two defining \(C\) among them. Two more general sections have no common zeros on \(C\). The projection is finite by ampleness and flat by smoothness and equal dimensions. Thus \(G_3=\pi_*(G|_Y)\) is a bundle of rank \(5h\) with its Hilbert polynomial fixed, namely \(P_3(G,j)\) in [the earlier calculation](COHOMOLOGY_WINDOW.md). In particular the number \(\gamma_3=\operatorname{ch}_2(G_3)\cdot H_{\mathbb P^3}\) is fixed independently of \(V\) and of the chosen projection, by Riemann-Roch.

On the coordinate line \(\ell\) with inverse image \(C\), the restriction of \(G_3\) is the direct image of \(G|_C\). A summand of degree \(a\) gives a nonzero map \(H^a|_C\to G|_C\), so \(a\le w+\kappa\). For the dual the corresponding direct image is that of \(G^\vee|_C\otimes K_C\otimes H^2|_C\), by duality for a finite morphism of smooth curves. Equivalently use Serre duality on both curves to test the sections of the dual. Since \(K_C=(K_X+3H)|_C\), this gives \(-a\le w+\kappa+5\). The same two bounds hold on general lines by semicontinuity of sections. A general plane contains such a line, and the ordinary slopes on that plane are bounded by these line bounds. Indeed a saturated subsheaf on the plane is locally free and injects after restriction to any line by torsion-freeness of its quotient. Apply also to the dual.

## Returning the cutoff

Use [the three-space estimate](THREE_SPACE_NEF.md) for rank \(r=5h\) and
\[
                   U=\max(w+\kappa+5,\sqrt{|\gamma_3|}).
\]
All positive cohomology on \(Y\) of \(G(j)\) vanishes for
\[
          j\ \ge\ (r+1)(\lceil10000(r+1)^7 U^2\rceil+1)
                                      +\lceil r U\rceil .
\]
Use the largest of these bounds for the specified choices of \(G\). Finiteness of \(\pi\) identifies the cohomology on the two threefolds. The restriction sequence for \(Y\subset X\) therefore gives injections from \(H^i(X,G(j))\) into all higher twists for \(i\ge2\), hence vanishing by Serre. Duality on \(X\) gives vanishing through degree two for the opposite twists. This proves (1). One may add the fixed line-bundle threshold for the auxiliary trivial lines in the two recurrences, obtaining (2) directly from their proof.

This result controls a whole range of cohomology groups without bounding the regularity of the starting bundle by that same expression. The later [conic argument](QUADRATIC_REGULARITY.md) gives the same quadratic bound for regularity, including positive-twist first cohomology.

[Check 289](receipts/289_quadratic_window.json) checks the rank and fixed character after pushforward, the curve duality shift, the two ranges in the recurrences and the nonzero leading value at \(p/16\).
