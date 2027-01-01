# The everywhere rank-two alternative fails a rational test

Keep the fixed even characters \(5+bZ\) on the very general fourfold of [the lattice proof](SURFACE_LATTICE.md). Use units of \(\Theta\). In [the Pfaffian description](PFAFFIAN.md) suppose the lifted bivector has rank two at every point, with image giving a subbundle \(W\subset V\) of determinant class \(-3u\theta\). Here \(u>0\), the divisor has class \(5u\theta\), and the plane on it is \(Q^\vee\). Then
\[
                c_2(W)\text{ cannot be horizontal in all seven directions.}
\]
In particular there is no such presentation with an image subbundle lifting through first order in the seven variables. This excludes the case where \(A\) has no central zeros and \(A\wedge A=0\) over that entire first-order base. It does not exclude a matrix of rank two only at the center or only on the divisor.

## The rank-three quotient

Write \(h=\theta|_X,\ P=Z+\tfrac85 h^2\). Normalize integrals by \(\int_X h^4\), so \(hP=0,\ P^2=48/325\) in the intersection calculation. Set \(C=c_2(W),\ c=c_2(V)=-bZ\). Then
\[
  c_1(V)=c_3(V)=0,\quad c_4(V)=c^2/2,\quad
  ch^2=8b/5,\quad
  Ch^2=4u^2+16b/25.
\]
Here \(ch^2\) and \(Ch^2\) are products with \(h^2\). The last identity follows from \(W|_Y=Q^\vee\) and the [divisor comparison](DIVISOR.md). In the quotient \(G=V/W\) of rank three, multiplication of Chern classes gives
\[
 \begin{split}
 c_1(G)&=3uh,\\
 c_2(G)&=c-C+9u^2h^2,\\
 c_3(G)&=3uh(c-2C+9u^2h^2),\\
 c^2/2&=C c_2(G)-3uh c_3(G).
 \end{split}
\]
The last equation uses \(c_4(G)=0\). It would need a correction if the image were a plane only off a finite set. Therefore
\[
        (C-c/2)^2=-c^2/4+27u^2 Ch^2-9u^2ch^2-81u^4.
\]

If \(C\) is horizontal, [the ambient calculation](SURFACE_LATTICE.md) gives \(C=(4u^2+16b/25)h^2+xP\) with \(x\in\mathbb Q\). It applies to the algebraic Chern class as well as a single surface. Since \(c=(8b/5)h^2-bP\), substitution gives
\[
       \tfrac{48}{325}(x+b/2)^2=
           11u^4+\tfrac{104}{25}u^2 b-\tfrac{5708}{8125} b^2 .
\]
This time integrality of the ambient lattice is unnecessary.

## The obstruction at three

Use \(p=u^2,\ w=2x+b\). The homogeneous equation is
\[
                  300w^2=89375p^2+33800pb-5708b^2 .
\]
Clear denominators and take a primitive integer triple \((p,b,w)\), allowing \(p\) now to be arbitrary. The right side modulo three is \((p+b)^2+p^2\). Thus \(3\mid p,b\). The right side is then divisible by nine, while \(300\) contains only one factor of three. This forces \(3\mid w\) as well, which is impossible for a primitive triple.

[Check 141](receipts/141_quartic.json) obtains the polynomial by formal division of \(c(V)\) by \(c(W)\) in the two-generator intersection ring and compares 336 triples. It checks every residue modulo nine. All 27 solutions are zero modulo three in all three entries. A one-unit change in the mixed coefficient defeats the first step.

## What a rank change would require

If \(A\wedge A=0\) on \(X\) itself and \(A\) has no zeros, the section \(\nu\) in (2) of the Pfaffian calculation vanishes at the center. Its first derivatives are well-defined sections of \(V^\vee(u)\) on \(X\), since a change of local frame multiplies the zero central section in the extra term. By differentiating \(\iota_\nu A=0\) they annihilate \(W\). Thus there is a linear map
\[
                     \mathbb C^7\longrightarrow H^0(X,G^\vee(u)).
\]
On its kernel the Pfaffian vector still vanishes over the dual numbers. A unit alternating entry at each point and the vanishing of all four by four Pfaffians give a rank-two image bundle there, including over the infinitesimal base. Hence the loss of Hodge directions for \(C\) is at most the rank of this map. The rational obstruction shows that the map must be nonzero. In particular \(H^0(X,G^\vee(u))=0\) is another sufficient test for exclusion. No automatic vanishing of that group is assumed.
