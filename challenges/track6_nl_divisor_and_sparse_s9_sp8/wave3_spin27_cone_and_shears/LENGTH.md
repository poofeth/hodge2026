# How many points can prevent a line quotient

Let \(G\to F\) be a generically invertible map between bundles of the same rank \(n\) on the fourfold \(X\). Let \(L=\det F\otimes(\det G)^{-1}\) have class \(qH\) for an integer \(q\ge1\), where \(H=\Theta^e\), \(e\ge12t+2\), and \(t\theta\) is the class of each of the twelve cuts. Write \(Y\) for the determinant divisor, and \(\Sigma\) for the subscheme given by the minors of size \(n-1\). Assume \(\Sigma\) is finite. It may be nonreduced. Write \(\ell\) for its length.

* If \(\ell<2q+2\), the quotient is a line on \(Y\).
* If \(Y\) has only isolated singularities, the same conclusion holds for \(\ell<(q+1)(q+2)\).

Consequently either bound in its indicated case suffices for [the arbitrary line argument](ANY_LINE.md) when the elementary kernel is generated off finitely many points in a fixed twist. Here \(\ell\) can be computed from the characters alone once finiteness is known. With \(d=c_1(L)\), \(a=\operatorname{ch}_2(F-G)\), \(b=\operatorname{ch}_3(F-G)\), we have
\[
                            12\ell=\int_X d^4+12a^2-24db .            \tag{1}
\]
Indeed the [expected codimension formula](https://arxiv.org/pdf/math/0105151#page=16) is \(c_2^2-c_1c_3\) for the difference, giving (1) by Newton identities. If \(\Sigma\) is empty a unit minor yields the local diagonal form with \(n-1\) units and the determinant equation. This is precisely the line quotient condition. For rank one it holds automatically. Finiteness is essential to the count. The [two-block examples](TWO_BLOCKS.md) have a curve of failure.

## A relation for the finite scheme

Assume \(\Sigma\ne\varnothing\). We recall the [Gulliksen-Negard resolution](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/20DB660A2EBA954498754A53BACDA9C5/S0008414X00003849a.pdf/examples-of-calabi-yau-3-folds-of-7-with-r-1.pdf#page=3) and give the needed argument. For \(\phi:G\to F\) the complex ending in \(\mathcal O_\Sigma\) is
\[
 \begin{split}
 0\to L^{-2}&\to\mathcal Hom(F,G)L^{-1}
   \to(\mathfrak{sl}(G)\oplus\mathfrak{sl}(F))L^{-1}\\
       &\to\mathcal Hom(G,F)L^{-1}\to\mathcal O_X\to\mathcal O_\Sigma\to0 .
 \end{split}
\]
The first four maps from the left are multiplication by \(\operatorname{adj}(\phi)\), then \(B\mapsto ((B\phi)_0,(\phi B)_0)\), then \((P,Q)\mapsto \phi P-Q\phi\), then \(A\mapsto\operatorname{tr}(\operatorname{adj}(\phi)A)\). The zero subscript removes the scalar trace. Compositions vanish by the two adjugate identities. Off \(\Sigma\) the ranks are \(1,n^2-1,n^2-1,1\) by reducing the matrix to identity or identity with one zero. In the latter case the third map gives all matrices with last diagonal entry zero. In either case the second has kernel the span of the adjugate. This proves exactness there.

At the remaining points the first arrow is still injective as a sheaf map. Its cokernel has depth at least three, since the local ring is regular of dimension four. The kernel of the next induced map would have finite length, hence vanishes. Repeating gives depth at least two and then one at the next two cokernels. This proves the resolution at these points too.

The resulting extension class in \(\operatorname{Ext}^4(\mathcal O_\Sigma,L^{-2})\) is nonzero. Locally it is the class of \(1\) modulo the entries of the adjugate, by the dual resolution. Its pullback to \(\mathcal O_X\) is zero, since the first extension at the right end splits upon pullback along its own surjection. By Serre duality the sections of \(K_X L^2\) therefore fail to span all their values on \(\Sigma\), including scheme multiplicities.

Put \(P=L H^{-q}\). The line \(K_X P^2\) is generated, since \(P\) comes from a flat line on the product and \(K_X=\Theta^{12t}|_X\). Choose a section nonzero at every support point. If forms in the \(H\) embedding of degree \(2q\) spanned the values on \(\Sigma\), multiplication by this section would contradict the relation. With \(b_j\) the first differences of the Hilbert function of the finite scheme as in [the slice estimate](SLICE_LENGTH.md), this means \(b_{2q+1}>0\). All earlier terms are positive too, giving \(\ell\ge2q+2\).

## The extra cost when the singularities are isolated

The first jet of the determinant section is a section of the first principal parts bundle \(J^1 L\), with zero scheme the singular scheme of the divisor. Its entries vanish scheme-theoretically on \(\Sigma\) by the derivative of the determinant. The bundle \((J^1L)^\vee\otimes H^{q+1}\) fits in
\[
           0\to HP^{-1}\to (J^1L)^\vee H^{q+1}
                                     \to T_X HP^{-1}\to0 .
\]
Both ends are generated. For the right end use \(T_X=\Omega_X^3 K_X^{-1}\), generation of \(\Omega_X^1\) from the product, and \(e-12t\ge2\). The left end has zero first cohomology by Kodaira vanishing. The middle is thus generated. Pairing its sections with the first jet gives equations of degree \(q+1\) on \(X\) through \(\Sigma\) with finite base locus under the stated hypothesis.

These are restrictions of ambient forms. Indeed the restriction of the degree \(e(q+1)\) polar sections from the product is onto by the Koszul resolution, since \(e(q+1)>12t\). The same holds at \(e\). The complete embedding of the product by \(\Theta^e\) is normally generated by the corresponding multiplication maps on the elliptic factors. For the latter, a degree at least three line \(A\) is normally generated. Here is a direct argument. Multiplication of sections of \(A\) with those of a degree-two line \(B\) is onto \(H^0(AB)\) by the evaluation sequence of the base point free pencil \(B\) and \(H^1(AB^{-1})=0\). Increase \(B\) one point at a time. Generation at that point for both factors supplies the one remaining value. This covers \(B=A^j\), \(j\ge1\).

We also need equations of \(X\) whose common zeros in the embedding are just \(X\). Quadrics suffice set-theoretically. Here is one verification for the present \(e\). Each elliptic factor is cut out set-theoretically by quadrics for degree at least four. Indeed projection away from a point of the curve uses the line with that point subtracted. For degree four the two independent quadrics exist by normal generation and dimension. They have no common surface since the curve is nonplanar and irreducible, and their complete intersection has degree four. In higher degree, a point outside the curve can be projected from a point of the curve chosen so the image is still outside the projected curve. The forbidden centers are endpoints of secants or tangents through the given point. There is at most one such secant or tangent line, since every subscheme of length at most four is linearly independent in degree at least five by the elliptic cohomology calculation. Pull back a separating quadric from the projected curve. This proves the assertion by induction. The product has the same property by the Segre minors and the factor quadrics multiplied by squares of nonvanishing coordinates in the other factors. Inside the product, \(X\) is cut out set-theoretically by hyperplanes in the degree \(e\) embedding. Multiply each of the twelve defining equations by sections of the generated line \(\Theta^{e-t}\). Thus the quadrics of the product restrict to equations cutting out \(X\) in its linear span. These arguments ensure that after restriction to a general hyperplane the equations through \(\Sigma\) in degree \(D=q+1\) have no common projective zero.

As in [the Hilbert function proof](SLICE_LENGTH.md), once \(b_j\le j\) the first differences are nonincreasing. From such a degree \(j\ge D\) onward they decrease strictly as long as positive. Therefore with \(T=2q+1\) we have
\[
                 b_j\ge \min(j+1,T+1-j),\qquad 0\le j\le T .
\]
For \(j\ge D\) this follows from positivity through \(T\) and the strict decrease rule. In particular \(b_D\ge q+1\). For \(j<D\), a value \(b_j\le j\) would force \(b_D\le j<q+1\). Summing proves \(\ell\ge(q+1)(q+2)\). This is a necessary lower bound. No equality example on \(X\) is claimed.

[Check 154](receipts/154_length.json) tests the adjugate resolution through rank five, including two missing ranks, and 2,002 instances of (1). It compares the triangular lower bound with an explicit tensor product of two one-variable truncated polynomial algebras and detects the need for the trace projection and for the degree of the equations.
