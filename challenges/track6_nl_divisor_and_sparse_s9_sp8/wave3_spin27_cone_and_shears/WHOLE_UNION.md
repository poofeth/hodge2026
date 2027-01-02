# A class on the whole union of thickened branches

In the period ring \(A=\mathbb C[[t_0,\ldots,t_6]]\) set
\[
 P=t_0\cdots t_6,\qquad R_h=A/(P^h).
\]
There is a compatible system
\[
                  \sigma_{R_h}(Z)\in K_0(\mathcal B_{R_h})_{\mathbb Q}
\]
of Adams weight two and multiplication eigenvalue 16, with central class \(c\) as in [the first gluing proof](DESCENT.md). In particular these are classes on **ordinary schemes**. On two branches they agree over all of \(A/(t_i^h,t_j^h)\), with unbounded order in each of the other five variables. The argument below also addresses higher intersections. [The integral comparison](WHOLE_TOWER.md) gives a single integral multiplier and rank-five representatives.

More generally replace \(P^h\) by a product of positive powers of any nonempty subset of the seven parameters. The claims about the rational class and its restrictions still hold. We use the normalization from [the tensor comparison](NORMALIZED.md). For the induction it suffices to obtain **some** ordinary rational class of the desired central second character on each base. Normalization then gives the stated choice and its compatibility under all the restriction maps. The single-factor case to any exponent is [the calculation along a whole branch](NORMAL_JETS.md).

## Joining two pieces

Write the product as \(uv\), where \(v=t_i^j\) is the last power. Let \(R=A/(uv)\), \(R'=A/(u)\times A/(v)\), \(J=(u,v)R\). Then \(R'\) is finite over \(R\) and is unchanged off \(V(J)\). For instance where \(u\) is invertible one has \(v=0\) and only the second summand remains. The corresponding map of the two abelian schemes is finite and gives an abstract blowup square with this center. Write \(K(C)\) for the K-theory spectrum of \(\mathcal B_C\), rationalized in this proof.

On \(R'\) take the two normalized classes by induction. For each \(n\ge1\), the ring \(R/J^n\) is a quotient of \(A/(v^n)\). The latter has a class by the single-factor calculation, so \(R/J^n\) also has a normalized class. Both ways of reaching \(R'/J^n R'\) agree in rational \(K_0\) by [the comparison of sections](NORMALIZED.md), applied on each of its two complete local factors. The factors need not be regular. These equalities hold at **every** \(n\), much more than the reduced intersection alone.

Let \(F_n\) be the homotopy pullback
\[
             K(R')\times^h_{K(R'/J^n R')} K(R/J^n).
\]
Each matching pair lifts to \(\pi_0 F_n\) by exactness. By [Kerz, Strunk and Tamme, Theorem A](https://arxiv.org/pdf/1611.08466#page=2), the groups
\[
                     \pi_{-1}\operatorname{fib}(K(R)\to F_n)
\]
form a pro-zero system. The original result on integral groups implies this after rationalization by exactness. Fix target \(n=1\), and start at an order \(n\) large enough to kill that transition. The boundary of the chosen lift at \(n\) becomes zero at the target, so its image in \(\pi_0F_1\) comes from \(K_0(\mathcal B_R)_{\mathbb Q}\). On \(R'\) the transition is the identity. Hence the resulting class on \(R\) has central second character \(Z\).

This proves the induction. The argument needs neither compatible choices of nullhomotopies nor an assertion of excision at the first intersection order alone. Renormalization on \(R\) preserves the prescribed normalized restrictions to both pieces.

## Comparing the base rings

A power series vanishes on every \(A/(t_i^h)\) precisely if every monomial is divisible by \(P^h\). Equivalently \(R_h\) is the subring of tuples in the product of the branch rings that agree on every pairwise intersection. For each monomial one takes the common coefficient on all branches where it is visible. This reconstructs a series modulo \(P^h\).

In the notation of [the earlier joined rings](NORMAL_UNION.md), whenever \(k\ge h\) and \(7k\ge L\) there is a natural map
\[
          R_k\longrightarrow
          S_{L,h}=A/\mathfrak m^L
           \times_{\prod_i A/(t_i^h,\mathfrak m^L)}
                         \prod_i A/(t_i^h).
\]
Thus one can recover the weaker gluing conditions by restriction. For \(L\le 7h\) the ring \(R_h\) itself supplies this map. Its image need not contain every allowed tuple. A term \(t_2^L\) put on branch 0 alone is allowed at order \(L\) in \(S_{L,h}\), but disagrees along the full intersection with branch 1. Also \(R_h\) maps onto the total point jet of order \(7h\), and \(P^h\) obstructs the same coordinate map at order \(7h+1\). These are algebraic statements about functions. Equality of \(K_0\) restrictions on the branches alone would not have proved the gluing of classes used here.

[Check 256](receipts/256_whole_union.json) tests the coefficient reconstruction with unequal powers, the two intersection thickenings, the order \(7h\), and the missing tuples in the earlier gluing.
