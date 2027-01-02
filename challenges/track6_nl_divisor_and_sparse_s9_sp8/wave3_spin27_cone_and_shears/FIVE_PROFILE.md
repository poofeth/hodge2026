# Negative twists and the middle cohomology profile

Take the rank-five bundles \(W\) of [the opposite-end construction](FIVE_SHARP.md). Keep the starting representative and order fixed and let \(p\) grow. As before use the twist unit \(L\). Put \(H=\int_X c_1(L)^4\), \(\rho=1/16\), \(d=2048\). For every fixed \(x\ge0\), and integers \(j\ge0\) with \(j/p\to x\), the following limits hold on the center. Write \(a_+=\max(a,0)\).
\[
 \begin{split}
 \frac{6h^1(W(-j))}{Hp^3},\quad
 \frac{6h^1(W^\vee(-j))}{Hp^3}
                   &\ \longrightarrow\ (1-x)_+^3 ,\\
 \frac{6h^2(W(-j))}{Hp^3},\quad
 \frac{6h^2(W^\vee(-j))}{Hp^3}
                   &\ \longrightarrow\
           d\left((2\rho-x)_+^3-4(\rho-x)_+^3\right).                 \tag{1}
 \end{split}
\]
In particular \(h^2(W)\sim Hp^3/3\). This is of order \(M^6\) in the maximal slope \(M\), with the topological K-class fixed. The second cohomology stays nonzero at negative twists of size \((1/8-\epsilon)p\) for each fixed \(0<\epsilon<1/8\). The parameter \(x\) measures twist divided by \(p\), independent of the period order. Along increasing orders one may always take \(p\) sufficiently large at each step to realize the same limits for any fixed finite list of \(x\).

## Low twists of the intermediate bundle

The presentation of \(E\) in [the moment proof](MOMENT_COST.md) has \(O(\log p)\) entries, with twists of absolute value \(O(\sqrt p)\) for fixed starting data. This count follows by counting binary digits, with bounded repetitions per digit. On the center for nonpositive twists, and also after adding any fixed twist, \(E\) and \(E^\vee\) in degrees zero through two have cohomology dimensions
\[
                           O(p^2(1+\log p)^4)=o(p^3).
\]
For \(E\) use the resolution by the fixed bundles and shifted lines. For \(E^\vee\) use the exterior-power resolution there. At twists of size \(O(\sqrt p)\) use the bound \(O((1+|k|)^4)\) on each fixed term twisted by \(k\), by the Hilbert polynomial, Serre vanishing and duality. At more negative twists all three groups vanish by duality and the positive vanishings of that proof. Indeed the same presentations give the vanishings for any twist larger than a constant times \(\sqrt p\), with a fixed additive constant. These estimates are uniform on the entire negative half-line.

Line bundles \(L_n\) have uniformly bounded cohomology in degrees one through three, by vanishing outside a fixed range. On the divisor \(D\), \(L_n|_D\) has the same property in degrees one and two. Their section numbers at positive twists have leading terms \(H n^4/24\) and \(dH n^3/6\). These statements are uniform as the smooth divisors change, by the Cartier sequence. The same is true for the divisors of \(L\) with \(d\) replaced by one.

## The divisor contribution

Use \(l=p/16\), \(t=O(\sqrt p)\). The monad on \(D\) for \(F(-j)\) is
\[
        L_k|_D\to (L_{l+k}|_D)^4\to L_{2l+k}|_D,\qquad k=t-j .
\]
More generally allow \(k\le C\sqrt p\), \(k/p\to-x\). The space of sections in the kernel of the second map is \(o(p^3)\). Indeed the four entries of the row have no common zero. The Koszul sequence, continued to the left, uses \(L_k^6,L_{k-l}^4,L_{k-2l}\) on \(D\). The section count is bounded by \(6h^0(L_k)+4h^1(L_{k-l})+h^2(L_{k-2l})\) there. Since \(k_+=O(\sqrt p)\), this is \(O(1+p^{3/2})\). The cohomology bundle therefore has \(o(p^3)\) sections, and its first cohomology has dimension
\[
                h^0(D,L_{2l+k})-4h^0(D,L_{l+k})+o(p^3).              \tag{2}
\]
Both statements follow by the two exact sequences of this monad and the line estimates. The leading term in (2), divided by \(Hp^3/6\), is the second limit in (1).

In the sequence for \(U\to E\to i_*F\), apply this calculation with \(k=t-j\). We get \(h^0(U(-j)), h^1(U(-j))=o(p^3)\), and \(h^2(U(-j))\) has the leading term (2). For \(U^\vee\), the additional term after \(E^\vee\) is \(F^\vee(d-j)\), with \(k=d-2l-t-j\) in the same monad. The section and first cohomology counts are now \(o(p^3)\), since \(2l+k\le d-t\). For the second cohomology duality on \(X\) gives
\[
                    h^2(U^\vee(-j))=h^2(U(j)\otimes K_X).
\]
At these nonnegative twists of \(E\) its first and second cohomology are \(o(p^3)\) by the same bounds and positive vanishings. The remaining term is \(h^1(D,F(j)\otimes K_X|_D)\), with \(k=t+j+\deg_L K_X\). Here all the Koszul contributions can enter.

For \(k\ge0\), use the Koszul resolution of the row and then subtract the incoming line in the monad. Up to \(o(p^3)\) the first cohomology equals
\[
 \frac{dH}{6}\big((2l+k)_+^3-4(l+k)_+^3+
                       6k_+^3-4(k-l)_+^3+(k-2l)_+^3\big).             \tag{3}
\]
To verify this carefully, the section complex of the Koszul sequence on \(D\) is exact at the four entries of the row up to bounded errors from cohomology in degrees one and two of the preceding line terms. In computing its alternating section count the same errors occur one step earlier. Concretely set \(J=\operatorname{im}(L_{k-l}^4\to L_k^6)\). Then
\[
 h^0(J)=4h^0(L_{k-l})-h^0(L_{k-2l})+O(1),\qquad h^1(J)=O(1).
\]
So the row kernel has \(6h^0(L_k)-h^0(J)+O(1)\) sections. The first cohomology of the incoming and outgoing lines is bounded, as is the second of the incoming line. This proves (3) using the leading section terms. The fourth finite difference of the unrestricted cubic is zero. Consequently the expression in parentheses is even in \(k\), and at \(k\ge0\) equals \((2l-k)_+^3-4(l-k)_+^3\). This gives the claimed limit also for \(U^\vee\).

## The cohomology of the rank-five output

The two exact sequences of (5) in [the construction](FIVE_SHARP.md) change the second cohomology of \(U\) by \(O(1)\) at the indicated twists, by the bounds for the line bundles. Use the dual monad for the other case. In degree one the high positive middle line maps by multiplication by \(s_+\) to the positive outer line, or by \(s_-\) in the dual. The other contributions in degrees zero and one are \(o(p^3)\) by the preceding estimates. Thus both first cohomology numbers equal
\[
                    h^0(X,L_{p-j})-h^0(X,L_{p-1-j})+o(p^3).
\]
This is the section count on the corresponding divisor up to \(O(1)\), proving (1). At \(x=0\) the two first-cohomology contributions, one in the dual calculation with the fixed canonical shift, balance the middle one in Euler characteristic.

[Check 284](receipts/284_five_profile.json) evaluates both cubic pieces, the fourth difference, the integer section counts on a projective-space model, the transitions at \(0,1/16,1/8,1\) and the effect of omitting a left Koszul term.
