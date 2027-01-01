# Correcting a large twist of a flat line difference

On the fourfold family over any \(S_h\), let \(R=\Theta^{-1}\) and let \(P\) be any line whose central restriction is in \(\operatorname{Pic}^0(X)\). For any integer \(u\), the integral K-theory class
\[
                              R^u(P-1)
\]
is a sum of at most **35 differences of lines**, each of the form \(R^i P^n\) with \(0\le i\le3\). Only the flat exponents \(n\) may be large. Consequently all the central terms used in the correction belong to one bounded family, even when \(u,P,h\) all vary. This removes a flat ambiguity in [the rank-four reduction](RANK_FOUR.md).

## The ring identity

Every product of five factors \(L_j-1\) for line bundles \(L_j\) vanishes in \(K_0\) of the **whole relative fourfold**. For relatively generated lines choose one section of each with no common zero on the center. This is possible by dimension, taking sections from the relative generating modules. Properness over the local base excludes common zeros everywhere. Take their Koszul complex and multiply by the product of the lines to get the assertion. For arbitrary lines, write
\[
           L-1=(LH^k-1)H^{-k}-H^{-k}(H^k-1)
\]
with \(H\) relatively very ample and \(k\) large. Expand and apply the first case. Thus the argument also works over the nilpotent parts of the joined schemes.

Set \(x=R-1,\ y=P-1\). Then
\[
                  R^u(P-1)=\sum_{j=0}^3 \binom uj x^j y .
\]
Negative exponents use the same finite expansion by nilpotence. For a given \(j\), process the powers \(y^r,\ 1\le r\le4-j\), in increasing order. If the current coefficient is \(n\), subtract
\[
                             x^j y^{r-1}(P^n-1)
\]
from the remaining expression and put it on the output list. Its first term is \(n x^j y^r\), so this leaves only larger powers of \(y\). All coefficients are integral. At the end there is no remainder.

The \(j=0\) contribution is just \(P-1\). The other six possible products have \(1\le j\le3,\ 1\le r\le4-j\). Expansion of each gives at most \(2^{j+r-1}\) pairs of lines with opposite signs. Thus the total is at most \(1+14+12+8=35\). No divisibility of the Picard group was used.

## Bounded presentations

Suppose a rank-five bundle \(B_h\) with bounded central restrictions gives the desired class up to the displayed correction with either sign. The correction gives a presentation
\[
          5+y_h|_X=[B_h]+[C_h]-[F_h],\qquad
                          \operatorname{rk} C_h=\operatorname{rk} F_h\le35
\]
by bundles from bounded central families. To present the rank-zero difference use \(B_h\oplus C_h\) and \(\mathcal O^5\oplus F_h\). This has common rank at most 40. More generally any presentation of the rank-zero class by a bounded family of central bundles works.

Apply [the rank-five construction](INTERLEAVE.md) to this new pair. The list of exponents and its ranks may now be fixed, padding up to one common rank. The vanishing and generation needed for all allowed entries hold at one fixed scale by uniform Serre vanishing for bounded families and for the finitely many tensor products and duals. These conditions on the center suffice to choose the maps over \(S_h\) by base change. The resulting central quotients are bounded. For instance the target terms have a uniform generating twist, hence so do the quotients. Their fixed Hilbert polynomial gives boundedness by a fixed Quot scheme, or the minimum slope bound gives a maximum slope bound since the rank and degree are fixed. This recovers the actual integral class and a uniform bound at the same orders.

[Check 142](receipts/142_flat.json) expands the signed line lists before comparing all integral binomial coordinates through dimension four. It covers both signs and \(u=10^{24}\), detects missing or changed flat powers and tests the failure of the fourfold truncation in dimension five.
