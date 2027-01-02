# Two consecutive surface twists suffice for the prescribed character

Fix \(S\subset X\) smooth cut by two copies of the very ample line \(H=\Theta^e\), \(s=H^4|_X\). Fix any integer \(k\). For a central rank-five bundle \(V\) with the given full character put \(F=V|_S\), \(B_j=h^1(S,F(j))\). If \(M=\mu_{\max,H}(V)\), normalized by \(s\), then
\[
 \boxed{\quad
    M\ \le\ \max(0,(\kappa+3)/2-k)
              +\frac{B_{k-1}+B_k+\chi(S,F(k))}{s},\qquad
                    K_X\equiv\kappa H.\quad}                          \tag{1}
\]
Thus boundedness is equivalent to a bound for just those two numbers on this one surface. Unlike [the moving tests](FEW_TWISTS.md) it uses the fixed numerical polynomial. For example a monad with the specified output over arbitrarily high joined orders need only give a fixed bound on the two groups of the output. It suffices also to bound the sum along a subsequence by \(o((\log h)^{1/4})\) by [the quantitative return](LINEAR_COST.md).

Indeed take one smooth \(C\) cut on \(S\) by \(H\). The restriction sequence gives
\[
      h^0(C,F(k)|_C)\le h^0(S,F(k))+B_{k-1}
                           \le \chi(S,F(k))+B_k+B_{k-1}.
\]
This last expression is nonnegative. By semicontinuity the bound also holds at a general complete intersection curve on \(X\). There the maximal slope subsheaf of \(V\) remains injective, and the lower bound for its section number by the index gives
\(\operatorname{rk}\cdot s (M+k-(\kappa+3)/2)\), by adjunction. This proves (1). Conversely bounded \(M\) gives boundedness of the bundles as in [the curve test](CURVE.md), hence the two bounds by semicontinuity.

## A single test can fail on the surface alone

On this very surface there are rank-five bundles \(F_m\) of trivial determinant and the prescribed **cohomological** second character \(bZ|_S\) with \(\mu_{\max,H}(F_m)\ge m/2\), yet bounded \(h^1(S,F_m(k))\) for the chosen \(k\). They do not show that the single test fails for restrictions of full fourfold bundles or for joined lifts. We construct them to indicate what extra information such an improvement would need.

Let \(R=H^k|_S\), \(K=K_S\). For \(P=R\) or \(KR^{-1}\) write
\[
       A_P=K H P^{-1},\qquad T_P=H^m A_P^{-1}P
                                        =K^{-1}H^{m-1}P^2 .
\]
In each case choose an integer \(c_P\) independent of \(m\), labeling the two occurrences separately even if the lines coincide. Take a configuration \(Z_P\) of \(h^0(T_P)+c_P\) general distinct points on \(S\), for \(m\) sufficiently large. There exists a bundle
\[
         0\longrightarrow A_P\longrightarrow U_P
                   \longrightarrow I_{Z_P}H^m A_P^{-1}
                                             \longrightarrow0 .      \tag{2}
\]
To see this, in the Ext sequence the prescribed local extension parameters are one-dimensional at each point. Their obstruction is in \(H^2(A_P^2 H^{-m})\). The dual map is evaluation at those points of
\[
                       K H^m A_P^{-2}=T_P H^{-1}
\]
by Serre duality, since it is dual to the map induced by restriction to the points. The number of points minus one exceeds \(h^0(T_P H^{-1})\) for large \(m\), by the positive linear leading term of the first Hilbert difference. General distinct points impose independent conditions up to the whole dimension. This follows by adding points off the zero set of a remaining section, and using openness for all the finitely many deletions. Hence a relation among the evaluation functionals can be chosen nonzero in all coordinates. Indeed after any deletion the remaining functionals span, so the kernel is contained in no coordinate hyperplane. The corresponding extension in (2) is locally free at each point by the two-entry Koszul presentation, and elsewhere it is already locally split.

Now \(U_P\otimes P\) has fixed left term \(K H\) and right term \(I_{Z_P} T_P\). Its right term has first cohomology of dimension \(\max(0,c_P)\), since \(T_P\) has no positive cohomology for large \(m\) and the general points have maximum evaluation rank. Its index is \(-c_P\). Define
\[
            F_m=U_R\oplus U_{KR^{-1}}^\vee\oplus\mathcal O_S .
\]
By duality the two summands after tensoring by \(R\) have bounded first cohomology and their indices are \(\chi(K H)-c_P\). Choose the two constants to sum to
\[
                 2\chi(K H)-4\chi(R)-\int_S bZ .
\]
This integer is fixed, with no positivity requirement. Then \(\chi(F_m\otimes R)=5\chi(R)+\int_S bZ\). The two determinants cancel, so Riemann-Roch and the dimension of top cohomology give precisely the stated second character. The first summand has degree per rank \(m/2\), proving divergence. The adjacent lower twist must grow at least linearly by the same curve calculation on \(S\).

[Check 299](receipts/299_two_twists.json) computes the surface index from the fourfold differences, the two line identities, the deletion test and the signed correction.
