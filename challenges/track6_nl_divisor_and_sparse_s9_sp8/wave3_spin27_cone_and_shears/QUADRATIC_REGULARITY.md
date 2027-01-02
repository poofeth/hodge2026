# A sharp quadratic generation bound on the fourfold

Fix a smooth connected polarized complex projective variety \((Y,L)\) of dimension \(d\ge2\), with \(L\) very ample. Put \(H=c_1(L),\ l=H^d\) and normalize slopes by \(l\). Let \(V\) be a bundle of fixed rank \(r\) with given numerical degrees \(c_1 H^{d-1}\), \(c_1^2H^{d-2}\), \(c_1 K_Y H^{d-2}\) and \(\operatorname{ch}_2 H^{d-2}\). For the applications one can take \(c_1=0\). Set \(M=\max(0,\mu_{\max,L} V)\).

There is an effective constant \(C\) depending only on these fixed data such that
\[
             \boxed{\qquad \operatorname{reg}_L V,\ 
                  \operatorname{reg}_L V^\vee\le C(1+M)^2.\qquad}       \tag{1}
\]
Here regularity at the integer \(R\) means \(H^i(V(R-i))=0\) for \(i>0\). In particular \(V,V^\vee\) are generated in every integer twist at least the right side of (1). For a bundle already given over a projective flat family over a Noetherian local base with this central polarization, using a relatively very ample \(L\), one can take the generating sections **on the full family**. No upper Chern characters appear in the constant. This includes the rank-five fourfold and rank-seventeen abelian variety of [the integral tower](WHOLE_TOWER.md). In the fourfold case the exponent for regularity is best possible even at fixed full character.

## A choice of constant

Put
\[
  \mu=\frac{c_1 H^{d-1}}{rl},\qquad
  \delta=\frac{(c_1^2-2r\operatorname{ch}_2)H^{d-2}}{l},
       \qquad \kappa=\frac{K_Y H^{d-1}}{l}.
\]
Use a very general flag cut by \(d-1\) members of \(|L|\) ending in a smooth connected curve \(C_1\). The first spread is at most \(r(M-\mu)\), since the upper slope is at most \(M\) and the mean is \(\mu\). Use the one-step estimate in the proof of [Langer's Addendum, Theorem 4.1 prime](https://annals.math.princeton.edu/wp-content/uploads/annals-v160-n3-p10.pdf#page=3) as in [the fourfold restriction](VANISHING.md). Dividing by \(l^2\), each successive squared spread is bounded by \(r\) times the previous one plus \(2\delta/r\). Thus absolute slopes on the curve, still normalized by \(l\), are bounded for \(V,V^\vee\) by
\[
            w=|\mu|+\sqrt{r^{d-1} r^2(M-\mu)^2+
                         \frac{2\max(0,\delta)}r\sum_{i=0}^{d-2}r^i}.
\]
Rank one needs only \(|\mu|\).

Choose two more sections of \(L\) with no common zero on \(C_1\). Together with the flag they define a finite flat projection \(\pi:Y\to\mathbb P^d\), with \(\pi^*\mathcal O(1)=L\). Indeed the sections have no common zero, ampleness makes the map finite, and the source and target are smooth of equal dimension. The curve is the scheme preimage of a line. For \(T=V,V^\vee\), write \(G=\pi_*T\) of rank \(s=rl\). Both \(\deg G\) and \(\gamma_T=\operatorname{ch}_2(G)\cdot H_{\mathbb P^d}^{d-2}\) are fixed by comparing the three highest coefficients in
\[
                        \chi(G(j))=\chi(T(j)).
\]
In detail the \(j^{d-2}\) coefficient multiplied by \((d-2)!\) downstairs is \(\gamma_T+\frac{d+1}2\deg G+s(d+1)(3d+2)/24\) by Riemann-Roch. Upstairs the corresponding terms are the degree of \(\operatorname{ch}_2(T)-c_1(T) K_Y/2+r\operatorname{td}_2(Y)\) against \(H^{d-2}\).

The summands on that line have degrees at most \(w\) by adjunction. A summand of degree \(a\) gives a nonzero map from \(L^a|_{C_1}\) to \(T|_{C_1}\). The dual restriction is the pushforward of \(T^\vee|_{C_1}\otimes K_{C_1}\otimes L^2|_{C_1}\), by finite duality. This bounds the negatives of the degrees by \(w+\kappa+d+1\) using curve adjunction. These bounds hold on a general line by semicontinuity. Take
\[
  U=\max\{1,w+|\kappa|+d+1,\sqrt{|\gamma_V|},\sqrt{|\gamma_{V^\vee}|}\},
  \qquad
  R=(s+1)(\lceil 300(s+1)^3 U^2\rceil+1)+\lceil sU\rceil .
\]
By [the conic and ruled surface estimate](CONIC_NEF.md), \(G\) is \(R\)-regular. All cohomology groups agree with those upstairs at the same twist, proving (1). Generation also follows from the surjection \(\pi^*\pi_*T\to T\) for a finite morphism. On a family the positive cohomology vanishes on the center in this range, so sections lift by cohomology and base change. The cokernel of evaluation vanishes on the family by properness over a local base.

## What this gives for monads

For the bundles \(W\) in [the rank-five construction](FIVE_SHARP.md) with parameter \(p\), both \(W,W^\vee\) have nonzero \(H^2\) at twist \(-p/16\) for sufficiently large \(p\) by [their cohomology profile](FIVE_PROFILE.md). To see a **positive** obstruction to regularity, first dualize. This gives nonzero \(H^2(W^\vee\otimes K_X(p/16))\) and the same with \(W,W^\vee\) exchanged. There is a fixed \(a\) such that tensoring any bundle \(T\) by \(K_X\) increases regularity by at most \(a\). Indeed use four successive surjections from fixed sums of negative powers of \(L\) onto \(K_X\) and the next kernels. Tensor the four steps by \(T\) and use the dimension bound to end the cohomology sequence. If the twists used have absolute value at most \(a\), regularity at \(R\) suffices to get regularity at \(R+a\) for the tensor product. Thus both regularities are at least \(p/16-O(1)\), whereas \(M=O(\sqrt p)\). This proves sharpness of the exponent in (1).

Conversely if the input \(V_h\) to that construction has central maximal slope \(M_h\), the threshold can be taken to be
\[
                         p\ \ge\ C'(1+M_h)^4                            \tag{2}
\]
among multiples of 16. In fact both \(A,A_0\) in [the moment correction](MOMENT_COST.md) can be taken \(O((1+M_h)^2)\). For the exterior powers through four apply (1) again. Their first two characters are fixed by the first two characters of \(V_h\) and their slopes are bounded by \(4M_h\) from above by tensor semistability in characteristic zero. Alternatively use their restrictions to the chosen curve and the tensor bound there in the projection proof. The generating twists and vanishings for the corrected \(E\) then start by \(O((1+M_h)^2+\sqrt{c_0}\sqrt p)\), with absolute dependence on \(c_0\) as in the construction. Choose \(c_0\) first, then the constant in (2). This suffices for every use of the auxiliary generation and vanishing there. The estimate bounds the cost of making the ends nonsplit. It does not make \(M_h\) independent of \(h\).

[Check 292](receipts/292_quadratic_regularity.json) computes the projection degrees by two formulas on the two original varieties, verifies the spread and the exponents, and tests the effect of the dual shift and a wrong Todd coefficient.
