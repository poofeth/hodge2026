# A divisor change preserving the character

Let \(X\) be the fixed fourfold. Write \(\Theta\) for a line of class \(\theta\), and use \(\Theta\) as the twist unit throughout this note. Suppose two bundles \(E,V\) have the same character
\[
                              5+bZ|_X,\qquad b\ge0 .
\]
Consider one elementary modification followed by a twist. More precisely take an effective Cartier divisor \(i:Y\hookrightarrow X\) in a positive polar class, a bundle \(Q\) of rank \(q\) on \(Y\), and a line \(N\) on \(X\), with
\[
                 0\longrightarrow V\otimes N^{-1}
                   \longrightarrow E\longrightarrow i_*Q
                   \longrightarrow0.                                 \tag{1}
\]
Here \(1\le q\le4\). Rank zero or five would just give a line twist after normalization. No smoothness or reducedness of \(Y\) is needed. Local freeness of \(Q\) **on \(Y\)** is part of the hypothesis.

There are only two possible nontrivial ranks, two and three. After duality only rank two needs analysis. In that case a flat twist of \(Q\) is also a quotient of \(V^\vee\). This gives a symmetry of cohomology groups that [excludes the interleaved presentations](DIVISOR_TEST.md) as a source of bounded examples by this operation.

## Determinants and ranks

At a local equation \(f\) of \(Y\) the injection in (1) has form
\(\operatorname{diag}(f I_q,I_{5-q})\) in suitable frames. Indeed the quotient is free over the local ring modulo \(f\), and a frame lifting a basis splits the surjection there. Taking determinants gives \(5c_1(N)=q[Y]\). Since \(\theta\) is primitive on \(X\) by weak Lefschetz and \(q\) is prime to five, put
\[
                  [Y]=d\theta=5u\theta,\qquad c_1(N)=m\theta=qu\theta
\]
with \(u\) a positive integer. In the relative situation a divisor line lifting over the full first-order base is already polar, by [the degree-two test](DEGREE.md).

Put \(K=\ker(E|_Y\to Q)\). The diagonal form gives \(0\to E(-Y)\to V\otimes N^{-1}\to i_*K\to0\), where \((-Y)\) means tensoring by the divisor ideal. Dualize and twist by that ideal to get
\[
             0\to V^\vee\otimes N(-Y)\to E^\vee\to i_*K^\vee\to0 .
\]
The dual of a quotient on a Cartier divisor contributes the twist by \(Y\) to the first sheaf Ext. This follows by resolving the local frame by multiplication by \(f\), with the inverse change of defining equation in the dual. Thus the new rank is \(5-q\), and the new normalizing line is \(\mathcal O_X(Y)N^{-1}\). The dual bundles have the same even character and zero odd characters.

Let \(z=i^*\theta\). Restriction of (1) including the first Tor term \(Q(-Y)\) gives in cohomology
\[
      (1-e^{-dz})\operatorname{ch}(Q)
                     =(1-e^{-mz})\,i^*(5+bZ).                          \tag{2}
\]
We can use this identity even on a nonreduced divisor. On \(Y\) the restriction with the Tor term is an exact sequence of locally free sheaves with locally free images, by the local diagonal form.

Every line on \(Y\) extends to \(X\). In fact [weak Lefschetz for an effective ample divisor](https://people.math.harvard.edu/~mpopa/571/chapter1.pdf#page=1) gives integral cohomology isomorphisms in degrees one and two. The exact sequence of the divisor gives the same isomorphisms on the structure sheaves by duality and Kodaira vanishing. Use the exponential sequence, also valid in the presence of nilpotents, and projective GAGA. In particular \(\operatorname{Pic}^0\) corresponds under restriction. Cup product by \(z\) on \(H^2(Y,\mathbb Q)\) is injective. Indeed after extension to \(X\), pair with all restricted degree-two classes and integrate against the divisor cycle with multiplicities. The form on \(X\) is that of \(\theta^2\) times \(d\), nondegenerate by hard Lefschetz.

Degree two in the power series (2), meaning cohomological degree four, now gives
\[
                     c_1(Q)=q(d-m)z/2 .
\]
For a degree-six class \(\xi\) on \(Y\) write \(\langle\xi\rangle\) for its integral divided by the integral of \(z^3\). We have \(\langle z i^*Z\rangle=-8/5\) by the [fourfold intersection](DEGREE.md). Comparing the cubic terms of (2) gives
\[
   \left\langle z\left(\frac{c_1(Q)^2}{2q}-\operatorname{ch}_2(Q)\right)\right\rangle
                   = q\left(\frac{d^2-m^2}{24}+\frac{8b}{25}\right)>0 . \tag{3}
\]
This excludes \(q=1\) since the left side would be zero. Duality excludes \(q=4\). For \(q=2\) we obtain
\[
                   c_1(Q)=3uz,\qquad
                   \langle z c_2(Q)\rangle=4u^2+16b/25 .
\]
These restrictions require equality of the given characters through codimension three. The second character alone gives the determinant but would not give (3).

## The two quotient maps

After duality if necessary let \(q=2\). Dualize (1) and tensor by \(N^{-1}\). For rank two, \(Q^\vee=Q\otimes(\det Q)^{-1}\), so
\[
       0\to E^\vee\otimes N^{-1}\to V^\vee
              \to i_*(Q\otimes P|_Y)\to0,\qquad
     P|_Y=\mathcal O_Y(Y)\otimes N^{-1}|_Y\otimes(\det Q)^{-1}.         \tag{4}
\]
The class of the last line is zero. The integral \(H^2(Y)\) has no torsion by the same Lefschetz isomorphisms, so \(P\) can be chosen in \(\operatorname{Pic}^0(X)\).

Now take a collection of modifications for which \(V\) lies in a bounded family. There is a fixed \(k_0\) such that for all \(k\ge k_0\), every flat line \(R\) on \(X\), and \(j=0,1,2\), one has
\[
 \boxed{\displaystyle
  H^j(X,E\otimes R(-k))\simeq
  H^{j+1}(X,E^\vee\otimes R\otimes P^{-1}\otimes N^{-1}(-k)).}        \tag{5}
\]
Indeed after any flat twist the groups in degrees zero through three of \(V,V^\vee\) twisted by \(-k\) or \(-k-m\) vanish uniformly by duality and Serre vanishing. The flat twists range over a fixed Picard variety. Apply (1) and (4) to identify both sides with \(H^j(Y,Q\otimes R|_Y(-k))\). For \(q=3\), replace \(E,V\) by \(E^\vee,V^\vee\) throughout (5), and use the new normalizing line of class \(2u\theta\). The bound \(k_0\) needs only boundedness on the central fiber.

[Check 131](receipts/131_divisor.json) derives the determinant and second-character equations by series division. It tests both orientations of the modification and rejects a sign error in the conormal and an extra twist in rank-two duality. The next [cohomology test](DIVISOR_TEST.md) uses (5) at the two ends of a presentation.
