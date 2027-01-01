# A full-character correction with shared line vertices

The [full-character correction](BALANCE.md) can be made using only regular two-block systems in such a way that **each individual product in the correction contains a common line as a vertex of its split quiver**. Its neighbors are joined to it by actual arrows. In fact one can arrange a long common list of slopes on the missing axis, with the flat parts aligned at one selected slope. The positive sum has character \(\exp(\lambda Z)\) after division by rank. Each product separately has irreducible curved arrows for the same equation direction on the six-plane.

This is still a direct sum. Sharing a line in the split quiver puts the corresponding coefficient spaces at the same vertex. It does not by itself force the arrow matrices to mix those spaces. A separate result, obtained by returning each product to the marked fiber, is an ordinary polystable hyperholomorphic bundle with the same full character up to a common rescaling and with six simultaneous directions.

## Sixteen copies

Let \(\chi\) be the full character of [the regular critical system](ROTATION.md), divided by rank. Work in its rational slope unit. Keep \(D=3C_1+4C_2+5C_3\) as equation direction. A packet consists of sixteen copies. Given
\[
   v\in\{I,IIJ,IJX,IJZ\},\quad a,b\in\{0,1\},\qquad
   g=P^a Q^b v ,
\]
apply \(S\mapsto(-1)^a gSg^t\) to that copy. The sign is the exchange of the elliptic groups. All transformations preserve the equation up to a common scalar on the square in each copy, since \(gDg^t=(-1)^{a+b}D\). Rescale the individual arrows. They preserve \(\chi\) as well. The color units and \(P\) permute the weighted block inputs and commute with the transform. The \(Q\) action is a retained rotation since \(Q=\pm C_1 C_2 C_3 P\). Evenness follows from the stack identities in [the determinant proof](PROFILES.md).

On the same choice of corner in all sixteen copies the sum is
\[
              \sum_{a,b,v}(-1)^a gSg^t=2\operatorname{tr}(QS)\,Q .      \tag{1}
\]
This is the orthogonal projection onto \(Q\) multiplied by sixteen. [Verifier 38](verify_38_packets.py) checks (1) on a basis and computes the following examples in the regular system. The indices start at zero in [the embedded list](verify_34_rotation.py).

| First and second inputs | Packet slope | Incident steps |
|---|---:|---:|
| \(0,0\) | \(0\) | 384 |
| \(1,5\) | \(9Q\) | 192 |
| \(3,12\) | \(-9Q\) | 192 |

An incident step here means changing one reflection by one incidence, leaving the other 31 unchanged. The calculation uses the actual transformed differences. Every step has spatial rank one and hence complex rank two. These are bidirectional edges of the underlying systems. The projected inputs of [the four-block construction](COUPLED.md) are not needed for this shorter argument.

All three choices still work after rotating the entire packet by any rational unit quaternion on color. This fixes \(Q\) and the equation direction. It allows us to correct the higher character without losing (1).

## Positive weights

Replace \(\chi\) by \(\chi^l,\ l=16\), **before** forming the two triples in [the color computation](BALANCE.md). The weights there change. In units of \(1/5887\) the degree-eight linear test on one factor is \(-3712\), the same-orientation pair gives \(-9984\), and a distinct pair among \(1,g,g^2\) gives \(4992\), now writing \(g=(I+IIJ+IJX+IJZ)/2\). Thus the aligned triple and the mixed triple give respectively
\[
 \begin{split}
  -3712(3l)-9984\binom{3l}{2}&=-11440128 ,\\
  -3712(3l)-9984\cdot3\binom l2+4992\cdot3l^2&=61440 .
 \end{split}
\]
Terms with just one high degree and some degree two are killed after color averaging for exactly the polynomial reason in the earlier proof. Thus use weights **5 and 931**. The resulting positive color average \(\Phi_l\) is a polynomial in \(Z',h'^2\) in the notation of that proof. Its logarithm has coefficients
\[
         W=132/29,\qquad D_0=336/29,\qquad b_0=-73/1682
\]
on \(Z',-h'^2/2,(Z')^2\). They are sixteen times the original three. For the quadratic term in \(Z'\) use additivity of that coefficient in the logarithm when all linear coefficients agree.

The finite construction there applies with count step \(x=1/22\) and shift step \(y=12/5\). Indeed \(-2b_0/(W^2x^2)=73/36\) and \(D_0/y^2=175/87\), the same Gaussian variances as in [29](receipts/29_cubature.json). Recompute the finite coefficient sum \(L_0\) of that proof for these data, and take \(N\) a sufficiently large multiple of 330 satisfying its displayed bound. This yields strictly positive rational weights on
\[
              n=N^2+Nx i,\qquad k=Ny j,\qquad
              |i|\le5,\quad |j|\le8 .
\]
We obtain \(\exp(N^2 W Z')\) from the terms \(\Phi_l^n e^{kh'}\). A common integral slope scale from the rotation is absorbed in \(Z',h'\). All multiplicities are cleared as in the earlier proof.

## Shared vertices and the remaining extension

Expand every product before taking the positive sums. There are \(3n\) packets in each product. The total twist is \(kQ\). For any integer \(r\) with \(|r|\le N^2\), choose \(|r-k/9|\) packets with the required sign and use the zero choice in all others. This is integral because \(N\) is divisible by 330. There is room by
\[
         N^2+8Ny/9 < 3(N^2-5Nx) .
\]
This gives a tuple of slope \(9rQ\), with steps as above. [The receipt](receipts/38_packets.json) checks the weights, the common divisibilities and the capacity inequality at its first permitted multiple. The inequality is increasing after division by \(N\).

Before identifying vertices, use independent generic translations **within** each product. Different tuples that have equal slopes then differ in their flat parts, since at any changed site the translation acts by a nonzero slope difference. Distinct types allow the tensor proof of irreducibility of the curved arrows. Fix one value of \(r\), for instance zero. By one further common flat twist on each product we can identify its selected tuple line with the same line in every product. Such twists affect neither internal differences nor the curved equation. At the chosen slope the direct sum now shares a vertex and has the stated incident arrows. In particular there are paths between the constituents in the underlying directed graph. At the coefficient level the original summands are still invariant. A change of basis at that vertex alone keeps them invariant in the new basis.

For the separate ordinary bundle claim, the graph return can be done simultaneously for the finite list. In the product with twist \(kh'\), remove that twist first and perform the stable return with the same rational parameter, clearing the isogeny denominators together. Restore the scaled twist afterwards. The normalized characters are preserved with one common scale. Adjust the final multiplicities by the ranks to keep the rational probabilities. All terms lift on the six-plane by [the stable rotation proof](ROTATION.md) and the lifted line twists. This last passage makes no assertion that a tuple line or an incident Ext class remains on the deformed stable factor.
