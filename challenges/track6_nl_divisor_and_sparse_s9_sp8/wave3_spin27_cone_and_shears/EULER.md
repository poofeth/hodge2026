# A monad with no zero positive column

Use the rank-five bundle construction on the fourfold over \(S_h\) in [the rank formula](INTERLEAVE.md). Write its injection as
\[
            g:T\to E=E_<\oplus\bigoplus_{i=1}^p H^{ia},\qquad p=4+s ,
\]
where \(s\) is the common rank in a presentation of \(y_h\) by two bundles. The summands involving these two bundles are all in \(T,E_<\). Take \(a\) large as in that construction. Take any fixed \(u\ge1\).

## The product on the whole base

Choose five sections of \(H^u\) with no common zero, all nonzero on the center. Such sections exist over \(S_h\) by the relative embedding, dimension four and properness. They give an injection \(\sigma\) and a locally free cokernel in
\[
   0\to\mathcal O\ \xrightarrow{\sigma}\ (H^u)^5
                     \xrightarrow{\rho} R\to0 .
\]
There is no retraction to the line on the central fiber. Each column of \(\rho\) is nonzero, since otherwise the other four sections of \(\sigma\) would vanish at the generic point. Put
\[
  P=\bigoplus_{i=1}^p (H^{ia+u})^5,\quad
  C=\bigoplus_{i=1}^p R(ia),\quad B=P\oplus E_<,\quad A=T.
\]
All twists here use \(H\). Write \(S,F\) for the direct sums of the twisted \(\sigma,\rho\). Let \(g_+,g_<\) be the two parts of \(g\), with \(g_+\) the part in the positive lines. Take an invertible map \(M:P\to P\) and any \(L:E_<\to P\). Define
\[
    \alpha=\binom{M^{-1}(Sg_+-Lg_<)}{g_<},\qquad
    \beta=F(M,L).
\]
Then \(\beta\alpha=FSg_+=0\) in \(\operatorname{Hom}_{S_h}(T,C)\). This calculation uses the actual deformations of the two unknown bundles only via the map \(g\), which exists over the joined base. Basis change identifies the cohomology with \(\operatorname{coker}g\), of exact class \(5+y_h|_X\). For \(M=1\), every positive column of \(\beta\) is nonzero and the last term has slope \(pa+5u/4\) on its top block. This exceeds the slope of every positive middle line. Several independent choices of sections also work, one for each \(i\).

## Arbitrary changes of the maps

Keep the terms and allow **any** pair of maps giving a monad of bundles. On the central fiber the cohomology always satisfies
\[
                             \mu_{\max}\ge pa .
\]
Indeed a top middle line \(H^{pa+u}\) cannot map to \(R(ia)\) for \(i<p\). The sequence above gives this from \(H^0(H^{-(p-i)a})=0\) and \(H^1(H^{-(p-i)a-u})=0\), using duality and Kodaira vanishing. For \(i=p\) the same argument gives all five constant columns of \(\rho(pa)\) as a basis of the Hom space. Thus the entire outgoing map on the top middle block has form \(\rho(pa)N\) with \(N\) a constant five by five matrix. If \(N\) is invertible its kernel is \(H^{pa}\). Otherwise the kernel contains \(H^{pa+u}\) from a constant null vector. Neither line can factor through \(T\), by the original choice of \(a\). Its image in the cohomology is therefore a nonzero subsheaf of at least the claimed slope.

[Check 128](receipts/128_euler.json) uses a frame with two local source coordinates, five positive middle columns and six other middle coordinates. It checks the product over the polynomial ring before truncating. Dropping the \(L\) correction fails in all 14 tests. In 56 separate tests an error in the source map contributes exactly \(t_0\cdots t_6\) to one product entry. It is invisible on all seven full branches and visible already at \(h=8\). The proof of the global map and slope statements uses the sequence above. The local frame computation alone would not supply them.
