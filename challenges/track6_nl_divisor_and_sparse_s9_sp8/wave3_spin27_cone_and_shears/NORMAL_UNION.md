# One integral tower with normal jets on all seven branches

We strengthen [the joined tower](TOWER.md). For a pair of positive integers \(L,h\), take
\[
 \begin{split}
    A&=\mathbb C[[t_0,\ldots,t_6]],\qquad A_L=A/\mathfrak m^L,\\
    B_{i,h}&=A/(t_i^h),\qquad B_{i,h,L}=A/(t_i^h,\mathfrak m^L),\\
    S_{L,h}&=A_L\times_{\prod_i B_{i,h,L}}\prod_i B_{i,h}.
 \end{split}                                                          \tag{1}
\]
There are compatible **integral** classes \(y_{L,h}\) on the ordinary abelian schemes over these rings with trivial determinant and central character exactly \(bZ\). One integer \(b>0\) works for all \(L,h\). At every pair of orders there is a rank-five bundle on the corresponding fourfold with exact integral class \(5+y_{L,h}|_{\mathcal X}\), and a rank-17 bundle on the abelian scheme with class \(17+y_{L,h}\). In particular the Hilbert polynomials in [the rank calculation](INTERLEAVE.md) stay fixed.

Here \(S_{L,1}=S_L\) from the original tower. We make the choice of integral multiplier and preimage in that construction **once, using the stronger diagram**. The result does not assert extension of an arbitrary previously chosen torsion ambiguity or of any previously chosen representative bundle. At \(L=h\) we have seven full branches with their first \(h-1\) normal derivatives, glued along the whole jet of total degree below \(h\). For example \(t_i^{h-1}t_j^{100h}\), \(i\ne j\), remains visible on branch \(i\). For \(h>1\) even the generic point of the branch sees nilpotents normal to it. The requirement of agreement across distinct branches in (1) is only through the finite jets. It does not identify their entire pairwise intersections.

## The comparison of spectra

Use \(K\) for the K-theory of the abelian schemes as in [the normal comparison](NORMAL_JETS.md). Set \(S'_h=S_{h,h}\) and \(B_h=\prod_i B_{i,h}\). On the cofinal diagonal,
\[
        S'_h=\{(f_i)\in B_h:\ f_i\bmod\mathfrak m^h
                            \text{ is the same in }A_h\text{ for all }i\}.
\]
The map to \(B_h\) is injective. This is a finite local \(A\)-algebra, since \(B_h\) is finite over \(A\) and the common constant detects units. Set \(J_h=\prod_i\mathfrak m^h B_{i,h}\). Its \(n\)-th power in either ring is \(\prod_i\mathfrak m^{hn}B_{i,h}\), by using elements separately supported on each branch. The inclusion \(S'_h\to B_h\) is an isomorphism off this closed center since the quotient has finite length. The corresponding finite map is proper. Apply [Kerz, Strunk and Tamme, Theorem A](https://arxiv.org/pdf/1611.08466#page=2) to the abstract blowup after passing to the abelian schemes. The same pro-zero total fiber and Milnor argument as for the original tower gives the homotopy cartesian square
\[
 \begin{matrix}
     \operatorname{holim}_h K(S'_h)&\longrightarrow&
                               \prod_i N_i\\
     \downarrow&&\downarrow\\
              \widehat K(A)&\longrightarrow&\prod_i\widehat K(A),
 \end{matrix}                                                        \tag{2}
\]
where \(N_i=\operatorname{holim}_h K(B_{i,h})\) and the bottom arrow is diagonal.

For detail on the lower corners, take the cofinal \(n=h\) after the limit in the powers of the center. Transitions preserve the ideals. On the right the branch quotient \(A/(t_i^h,\mathfrak m^{h^2})\) lies between \(A_{h^2}\) and \(A_h\), giving the ordinary point completion. On the left use
\[
             A_{h^2}\longrightarrow S'_h/J_h^h\longrightarrow A_h .
\]
The first arrow restricts a series to each branch, and the second takes the common jet. One composite is ordinary truncation. Starting instead at \(S'_{h^2}/J_{h^2}^{h^2}\), the common series at that level already determines all seven images in \(A/(t_i^h,\mathfrak m^{h^2})\). This proves the other composite is the required transition. These descriptions give the restriction arrows in (2).

## Clearing denominators once

On the bottom left take the class \(z\) of [the normal comparison](NORMAL_JETS.md). On the top right take the seven lifts \(v_i\) proved there. These agree on the bottom right in rational \(\pi_0\), including the possible first derived limits. As in [the original tower](TOWER.md), on these three corners rationalizing after the limit agrees with taking the limit of rational spectra. Indeed the relative spectra over the respective constant reductions are rational by nilpotent rigidity. Denominators can therefore be cleared by one positive integer in the ordinary homotopy groups. The resulting integral discrepancy in the lower right is a single torsion element. Multiply by its order, giving the fixed integer \(b\) overall.

Integral exactness for the homotopy pullback (2) now yields a class in \(\pi_0\operatorname{holim}_h K(S'_h)\) with the required images. Denote its evaluations by \(x'_h\). Add \([(\det x'_h)^{-1}]-1\) as in the tower proof. This gives honest integral K-classes of trivial determinant and does not alter the central character, since the first Chern class of the central determinant vanishes. Restriction from a diagonal index \(m\ge\max(L,h)\) to \(S_{L,h}\) gives the stated \(y_{L,h}\), independently of \(m\). The maps are the actual ring maps on the fiber products and respect the two sets of restriction identities. The interleaving rank reduction uses only the relative very ample line, dimension and a local base with algebraically closed residue field, so applies unchanged.

## The resulting one-variable question

For branch \(i\), put \(D_i=A/(t_i)\), \(K_i=\operatorname{Frac}(D_i)\). There is a canonical coordinate identification
\[
            B_{i,h}\otimes_{D_i}K_i=K_i[x]/(x^h),\qquad x=t_i .
\]
The tower thus gives rank-five bundles at arbitrarily high orders across **one missing parameter** over the geometric generic point of the six-plane. This uses actual nilpotents on the branch. Restricting the old common point jet alone to that generic point would give the zero ring. The central Hilbert polynomial here means the polynomial on the fiber at \(x=0\), and agrees with the Gaussian one by flatness over the branch for each bundle. The fiber bundles for different orders may differ.

If the maximal slopes on these fibers are uniformly bounded at arbitrarily high orders, the same finite type Quot and [strong Artin argument](FILTERED_LEVELS.md) over \(\overline K_i[[x]]\) gives a bundle throughout this one-variable family, with a prescribed center from a sufficiently high order. The existence of that bound remains a separate question. This assertion about a bundle does not identify its exact higher K-classes. A bound on the generic fiber is a weaker requirement than a bound on the special one by openness of the slope bound in each algebraic family.

[Check 188](receipts/188_normal_union.json) tests the maps on monomials, the double truncation, both sides of the common jet and the change under passage to the generic point.
