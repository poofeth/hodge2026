# A divisor change that does give a bounded result

Here is a positive example for the [divisor test](DIVISOR.md). Start from a given rank-five bundle \(V\) with trivial determinant. For each sufficiently large \(u\) we construct a new unstable bundle \(E_u\) with
\[
    [E_u]=[V^\vee],\qquad \mu_{\max,\theta}(E_u)\ge u/4,
       \qquad 0\longrightarrow V(-2u)\longrightarrow E_u
                     \longrightarrow i_*Q\longrightarrow0.            \tag{1}
\]
We measure degrees in units of \(\Theta\), of class \(\theta\). Here \(Q\) has rank two on a divisor \(Y\) of class \(5u\theta\). Thus a single normalized modification recovers **exactly the same \(V\)**. For an even character the initial and final characters agree. With \(V=\mathcal O^5\) this gives an unconditional example over every joined base, with no primitive part. Starting from the unknown bounded \(V\) of nonzero primitive character would be circular.

## The global maps

Put \(L=\Theta^u\). Choose a surjection \(f:V\to L\), with kernel \(J\) of rank four and determinant \(L^{-1}\). For sufficiently large \(u\), the bundle \(V^\vee\otimes L\) is generated and a general section has no zero by the dimension. Choose an alternating form on \(V\) with values in \(L^2\). Its restriction to \(J\) gives
\[
                         B:J\otimes L^{-2}\to J^\vee .
\]
The Pfaffian is a section of \((\det J)^{-1} L^4=L^5\). At every point the allowed values fill all alternating forms on \(J\), since \(\bigwedge^2 V^\vee\otimes L^2\) is generated. For a general choice, rank zero never occurs since its codimension is six. The rank-two locus \(Y\) is a divisor. Indeed at a fixed point we can choose rank four, and the Pfaffian line is ample. A general choice even gives a smooth central divisor, by transversality to the smooth rank-two stratum. Locally near \(Y\) a unit entry splits a two by two alternating block. In the remaining two by two block the only coefficient is the Pfaffian times a unit. Consequently \(B\) is injective and has cokernel \(i_*Q\) with \(Q\) locally free of rank two on \(Y\).

Put \(W=\ker(J|_Y\to J^\vee|_Y\otimes L^2)\). Then \(Q=W^\vee\). The quotient \(J|_Y/W\) has a perfect alternating pairing into \(L^2\), so it has determinant \(L^2|_Y\). This gives \(\det Q=L^3|_Y\).

The form came from \(V\), so \(B\) lifts to a map \(J\otimes L^{-2}\to V^\vee\). Together with \(f^\vee\) it gives
\[
  0\to (J\otimes L^{-2})\oplus L^{-1}
            \to V^\vee\to i_*Q\to0 .
\]
Dualizing and twisting by \(L^{-2}\) gives (1), since \(Q^\vee\otimes L^3|_Y=Q\). The initial bundle is
\[
                         E_u=J^\vee\oplus L^{-1}.
\]
Its class is \([V^\vee]\) by the sequence for \(f\), and its rank-four summand has degree \(u\).

All maps can be chosen over the joined base for a **given** bundle \(V\) there. Relative Serre vanishing and base change give the sections with the requested central choices. The no-zero conditions persist by properness, and the Pfaffian is a relative Cartier equation by flatness and regularity on the central fiber. The two by two reduction works over the local rings with nilpotents. When \(V\) varies with the order the necessary \(u\) may vary too.

## The test in the reverse direction

Conversely suppose (1) holds for a bounded family of \(V\)'s with \(u\to\infty\). For this paragraph take the displayed lines exactly, with \(\det V=\mathcal O,\ \mathcal O(Y)=L^5\) and \(\det Q=L^3|_Y\). These are the untwisted choices in (1). A version with the flat factors is obtained by retaining the actual determinant lines in the exterior powers. From the dual sequence \(V^\vee\to i_*Q\) get a rank-two subbundle \(Q^\vee\subset V|_Y\). Take its exterior square. The resulting nowhere zero section on \(Y\) has a unique lift
\[
            A\in H^0(X,\textstyle\bigwedge^2 V\otimes L^3).
\]
Indeed the restriction sequence uses \(\bigwedge^2 V\otimes L^{-2}\), with zero cohomology in degrees zero and one by boundedness, duality and Serre vanishing. In a family over the joined base it suffices that the same vanishings hold at the center, as in [the central vanishing argument](OUTER.md).

Write \(s\) for the defining section of \(Y\). The rank-two condition on \(Y\) implies
\[
             \tfrac12 A\wedge A=s\nu,\qquad
             \nu\in H^0(X,V^\vee\otimes L),\qquad
                          \iota_\nu A=0.                              \tag{2}
\]
The first equation follows by division by the Cartier equation, using \(\bigwedge^4 V=V^\vee\) under the chosen determinant. The second is the signed Pfaffian identity for a five by five alternating matrix, followed by cancellation of \(s\). The signed vector of four by four Pfaffians is in its kernel, as one sees by expanding a six by six Pfaffian with two equal rows and columns.

This also recovers \(E_u\) from \(A\) and \(s\). Inside \(V\otimes L^3\) it is the preimage of \(Q^\vee\otimes L^3|_Y\) under restriction. Indeed the local diagonal form gives this description, with \(Q^\vee\subset V|_Y\) obtained by dualizing the original modification. Therefore
\[
              E_u=\operatorname{im}\big[
              s\,1,\ A\big]:(V\otimes L^{-2})\oplus V^\vee
                                       \longrightarrow V\otimes L^3 ,
\]
where the equality denotes the image sheaf of the displayed map. Modulo \(s\) the image of \(A\) is exactly that two-plane.

In the positive construction the section in (2) is, up to a nonzero constant, \(f\). On \(J\) the complementary bivector to \(B\) lies in \(\bigwedge^2 J\otimes L^3\) since \(\det J=L^{-1}\). Its image on \(Y\) is \(W\) and its Pfaffian is \(s\) up to a choice of determinant frame. This gives (2) with \(\nu=f\), after choosing compatible frames. For an arbitrary modification (2) alone does not ensure that \(\nu\) is nonzero or has no zeros. Those possibilities must be tested.

[Check 134](receipts/134_pfaffian.json) tests the complementary four by four matrices, all 1,024 binary evaluations of the multilinear five by five kernel identity, and the class equations. It rejects a wrong Pfaffian sign, a wrong twist and the rank-zero case, where the quotient ceases to be a rank-two bundle on the divisor.
