# A lower bound of one full twist from the monad equation

Keep the slope units of [the two slope tests](TAILS.md), so \(H\) has slope one. Use \(H=e\theta\) on the fixed fourfold. Suppose the three terms are sums of the following bundles.

* At nonzero integer levels \(j\), use any numbers of \(H^{ja}\) for a common positive integer \(a\).
* At zero use three arbitrary bundles \(A_0,B_0,C_0\), possibly zero. These can contain the unknown \(D_+,D_-\) and polar corrections.

Assume \(V\) has rank five and central character \(5+bZ|_X\), \(b\ge0\). Require the signed zero-level character \(B_0-A_0-C_0\) to be \(m_0+bZ|_X\), where \(m_0\) is its signed rank. In particular the polar terms cancel through degree four. Define
\[
         L=\sum_{D=A_0,B_0,C_0}\sum_i|\lambda_i(D)|
\]
with all slope multiplicities. Assume \(L<a\) and \(C_0\otimes H^l\) generated for some \(l<3a\). The latter is automatic for sufficiently large \(a\) after fixing the low bundles. Both assumptions are explicit. They need not hold for an arbitrary presentation at the available twist.

**Claim.** If the signed rank \(m_j\) is nonzero at any nonzero level, every monad with these terms satisfies
\[
                         \boxed{\ \mu_{\max}(V)\ \ge\ a-L.\ }          \tag{1}
\]
There is no assumption that a highest term of \(B\) maps to zero in \(C\). In particular, when the low bundles have slope zero and are semistable, the lower bound is \(a\). The earlier numerical bound \(3a/4\) is strict for those actual maps. This result applies to any product-zero lifts over the joined schemes, because restriction to the center preserves both exact sequences. It is a lower bound for this type of presentation, not for arbitrary representatives of the compatible classes.

## The unique numerical list below the bound

Suppose \(M=\mu_{\max}(V)<a-L\). Use the integers \(d_i\) in [the slope proof](TAILS.md) for the signed ranks. Their total and first two moments vanish by (3) there. At any nonzero integer \(i\), the threshold \(a|i|\) gives the exact signed tail \(a d_i\). All slopes at level zero have absolute value below \(a\). At zero the error in \(a d_0\) is at most \(L\). Equations (1) and (2) of that proof force
\[
  d_0\le3,\qquad d_{-1}\le2,\qquad d_{-2}\le1,
                    \qquad d_i\le0\quad\text{elsewhere}.
\]
The sum of positive entries weighted by \(i^2\) is therefore at most six. No negative entry can lie outside \([-2,2]\), and their absolute sum is at most six. [Check 125](verify_125_monad.py) enumerates the 209 possibilities before the moment equations. There is only one nonzero solution,
\[
 (d_{-2},d_{-1},d_0,d_1)=(1,-3,3,-1),\qquad
               (m_{-3},\ldots,m_2)=(1,-5,10,-5,5,-1).                \tag{2}
\]
For a direct check weight the sum by \(i(i+1)\). The only possible positive contribution is 2 at \(-2\), and it can only be canceled by a single negative unit at \(1\). The other two moments determine the remaining entries. If there is no positive contribution, all terms vanish by the same two moments.

## Removing extra copies

Use ordinary elimination of invertible constant blocks between equal **nonzero** powers at the center. When one such entry is invertible the complex splits off an identity pair by changing rows and columns. The component of the other map touching this pair vanishes by \(\beta\alpha=0\). Iterate. This does not change the signed ranks, \(V\), or the bundles at zero. Thus equal nonzero levels have zero maps. There are no maps from higher levels to lower ones by the slope assumptions, including the levels next to zero.

The following observations track possible extra terms in this reduced complex. The degree of any subsheaf of \(V,V^\vee\) is at most \(4M\). Images generically of rank five have degree at most zero. If a subsheaf \(S\subset\ker\beta\) is used, its image in \(V\) has degree \(\deg S-\deg(S\cap\alpha A)\), with the analogous formula on the dual monad.

1. No nonempty level above 2 can remain. At the largest such level there is no source \(A\) since it could not map injectively. A middle line at that level would have zero outgoing map, and could not factor through \(A\). It would give a slope exceeding \(M\). With zero signed rank this empties the level. The same argument on the dual monad excludes levels below \(-3\) since \(\mu_{\max}(V^\vee)\le4M<4a\). At 2 the argument gives just the one line in \(C\). At \(-3\) there is no term in \(C\).
2. Let \(v\) be the number of middle lines at \(-3\). In the dual monad they give a subbundle of the kernel of degree \(3va\). Its intersection with the incoming bundle \(C^\vee\) has rank at most \(v-1\) by slope, and degree at most \(2(v-1)a\). Its image in \(V^\vee\) has degree at least \((v+2)a\). Thus \(v=1\) by (2), and \(A\) has no line at \(-3\).
3. A term of \(C\) at \(-2\) could be covered only by the one line at \(-3\), impossible for a surjection. If there were \(v\) middle lines at \(-2\), use them together with the line at \(-3\) on the dual side. They lie in the dual kernel by the preceding step and elimination. The intersection has rank at most \(v\) and degree at most \(va\). The image has degree at least \((3+v)a\), forcing \(v=0\). So \(A\) at \(-2\) is exactly five lines. A term of \(C\) at \(-1\) could now be covered only from \(-3\), also impossible.
4. No line of \(A\) at 1 can enter \(B\). Suppose the middle has \(v\ge5\) lines at 1. Their only possible outgoing block is to the line at 2. Its kernel has degree at least \((v-2)a\). The intersection with \(\alpha A\) has degree at most the sum of positive slopes of \(A_0\), at most \(L\). Hence \(v=5\) and \(C\) has no line at 1. Call this kernel \(K_+\). Its image in \(V\) has degree at least \(3a-L>3M\), hence rank exactly four. In particular the map to the line at 2 is nonzero, since a zero map would give degree at least \(5a-L\). The kernel \(K_+\) meets \(\alpha A\) trivially.

## The terms at zero

Write \(\phi:B_0\to C_0\), \(U=\ker\phi\), and \(u=\operatorname{rk}U\). The composite of the two zero blocks is zero. The other routes from \(A_0\) to \(C_0\) vanish by slopes. Projection from \(\alpha A_0\) to \(U\) is generically injective, since otherwise the kernel would meet \(K_+\). Thus \(\operatorname{rk}A_0\le u\).

The kernel inside \(B_1\oplus U\) of the remaining map to \(C_2\) has rank \(4+u\) and degree at least \(3a+\deg U\). Here subscripts on nonzero levels denote the whole corresponding sum of powers. We have
\[
       \deg U\ge -\sum_i|\lambda_i(B_0)|-\sum_i|\lambda_i(C_0)| .
\]
The image of that kernel in \(V\) has positive degree at least \(3a-L\), so has rank four. Its intersection with \(\alpha A\) has rank \(u\). If \(u>\mathrm{rk}\,A_0\), the degree of this intersection is at most \(\sum_i|\lambda_i(A_0)|-a\), using at least one negative line slope. That would give image degree at least \(4a-L>4M\). Thus
\[
                          \mathrm{rk}\,A_0=u .
\]
The projection of \(\alpha A_0\) onto \(U\) is an isomorphism at the generic point. Any remaining source at \(-1\) could only map into \(B_0\oplus B_1\), with its \(B_0\) projection in \(U\). Subtracting the matching vector of \(\alpha A_0\) at the generic point would give a nonzero intersection with \(K_+\). Hence no such source remains. The middle at \(-1\) is exactly ten lines.

## The quadratic equation and the sign contradiction

Put \(W=\operatorname{coker}\phi\), of rank five by (2) and the rank of \(U\). We have \(\deg W=\deg U-\deg A_0\ge0\). The composite \(\beta\alpha=0\) projected to \(C_0\) and then to \(W\) gives an actual complex
\[
           (H^{-2a})^5\ \xrightarrow{g}\ (H^{-a})^{10}
                                \xrightarrow{f} W,\qquad f g=0 .      \tag{3}
\]
Here no arrow from \(A_{-2}\) can enter \(B_{-3}\). The \(B_0\) contribution goes to zero in \(W\) and the \(B_1\) contribution cannot enter \(C_0\). Exactly as for the level \(-1\) argument, \(g\) is injective at the generic point. Otherwise its kernel projects into \(U\), and subtraction of the matching \(\alpha A_0\) vector contradicts the zero intersection with \(K_+\). Thus it is an injection of sheaves.

The cokernel \(R\) of \(f\) is a quotient of \(H^{-3a}\), by surjectivity of the original \(\beta\) onto \(C_0\). It is also a quotient of \(C_0\). Thus \(R=\mathcal O_Y\otimes H^{-3a}\) for a closed subscheme \(Y\), possibly empty, and \(R(l)\) is generated. Since \(l<3a\), a positive-dimensional \(Y\) is impossible by restriction to an integral curve in its support. The cokernel has finite support.

Now \(\mathcal W=\operatorname{coker}g\) has rank five, degree zero and \(\operatorname{ch}_2(\mathcal W)=-5a^2 H^2\). The map \(\mathcal W\to W\) has torsion kernel by (3) and the finite cokernel. Degrees give
\[
          0=\deg W+\deg\ker(\mathcal W\to W).
\]
Both terms are nonnegative. Thus the kernel is supported in codimension at least two. Also \(A_0\to U\) is an isomorphism in codimension one, since the determinant divisor of this generically invertible map has degree zero. The kernel \(U\) of a map of bundles is reflexive on the smooth fourfold by the depth criterion. Consequently \(U=A_0\) up to the indicated isomorphism.

The signed low character now gives \(\operatorname{ch}_2(W)=-bZ|_X\). Comparing the two rank-five cokernels would require the effective codimension-two class of the torsion kernel to have character
\[
               -5a^2H^2+bZ|_X .
\]
Its degree against \(\theta^2\), divided by \(t^{12}16!\), is \(-5a^2e^2-8b/5<0\), an impossibility. This proves (1). [Check 125](receipts/125_monad.json) tests the signed pattern, the rank and degree bounds, the block product and this sign. It also gives a control for why the dimension of the cokernel matters. Five Koszul pairs can carry a codimension-two correction, but their coincident zero has a five-dimensional cokernel that a single extra line cannot cover.

The proof uses a central consequence of the monad equation. It does not certify the existence of lifts by checking a product only at the center. For constructions over \(S_h\) the product must vanish identically on that base, including its nilpotents.
