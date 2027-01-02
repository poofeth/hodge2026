# Counting the sections in all normal degrees

Let \(G\) be a rank \(r\) vector bundle of trivial determinant
on the \(n\)-th ideal power neighborhood of a smooth complete
intersection surface cut by \(p\) sections of \(L\). It may
be given on a larger box of separate powers. Allow a period jet
over a principal ring \(K[x]/x^h\) in characteristic zero. Work
over an algebraically closed \(K\). Write \(F\) for the restriction
to the reduced central surface \(S\), and put
\[
 \begin{split}
    H&=\int_S c_1(L)^2,\qquad K_S\equiv\kappa L,\qquad
        \delta=H^{-1}\int_S c_2(F),\\
    M&\ge\mu_{\max,L}(F)
       \quad\text{with degrees divided by }H .
 \end{split}
\]
Use the geometries of [the earlier surface estimate](SLOPE_COST.md),
so \(\kappa>0,\ \chi(\mathcal O_S)>0\). Use its constants
\[
 \begin{split}
    w&=\left\lceil\sqrt{r^3 M^2+4|\delta|}\right\rceil,\qquad
    q=w+\lceil\kappa\rceil+3,\\
    B&=\left\lceil
       2r(2q+1)(Hq+1)+H|\delta|+rH\kappa^2/8\right\rceil,\qquad
    k_0=8r(q+2).
 \end{split}
\]
Then \(h^1(S,F(j))\le B\) for **every** integer \(j\).
For this bound one only needs the middle interval there and
monotonicity on the two tails. No estimate on the length of
either tail enters here.

Put \(t=\lfloor(n-4)/(3r)\rfloor\). If
\[
     t\ge2k_0,\qquad
       \frac{Ht^2}{16}{\lfloor t/2\rfloor+p\choose p}
                         > B{n+p-1\choose p},                         \tag{1}
\]
then \(r\) sections of \(G(t)\) on the **whole jet and neighborhood**
have a determinant which is nonzero on the central neighborhood.
This is enough for the [single-frame formula](FRAME_POLE.md).
They need not generate even at one point of the reduced surface.

In particular it suffices to take
\[
 n\ \ge\ n_0(M)=
  1+\left\lceil\max\left(12r+16,\ 8rk_0,\
                      16r\sqrt{(8r)^p B/H}\right)\right\rceil .        \tag{2}
\]
Indeed \(t\ge n/(4r)\) in this range and the ratio of binomial
coefficients on the left and right of (1) is at least
\((t/(2n))^p\), by comparing the \(p\) individual factors.
For fixed rank, geometry and second Chern number this has
**linear** growth in \(1+M\). The constants are only sufficient.

## The cost of missing one generic direction on the surface

Fix \(k\ge k_0\). A subspace \(A\subset H^0(S,F(k))\) that
fails to generate at the generic point has codimension at least
\(Hk^2/4\). To see this, take the saturation \(F'\subset F\)
of the sheaf generated after untwisting. Its rank is at most
\(r-1\). On a general curve of \(|L|\), \(F'\) still embeds
in \(F\) and has maximal slope at most \(w\), by the restriction
estimate in [the surface proof](SLOPE_COST.md). Indeed one
avoids the finite singular sets and uses the estimate for
\(F\) itself. It holds also on the surface. Restricting repeatedly
to this curve, and subtracting points for the bound on sections
of each curve bundle, gives
\[
 \begin{split}
  \dim A&\le\sum_{j=-w}^k(r-1)(H(j+w)+1)
               \ \le\ \frac{(r-1)H}{2}(k+q+2)^2 ,\\
  h^0(S,F(k))&\ge\frac{rH}{2}k(k-\kappa)-H|\delta| .
 \end{split}
\]
The second bound uses surface Riemann-Roch and duality since
\(h^2(S,F(k))=0\). Subtract and use \(2|\delta|\le q^2/2\).
After dividing by \(H/2\), the lower bound for the difference
is at least
\[
               k^2-3r(q+2)k-r(q+2)^2\ \ge\ k^2/2 .
\]
This proves the codimension bound without a regularity estimate
for the surface bundle.

## A single bound for both sorts of lifting loss

Write \(N_j={j+p-1\choose p-1}\) and let \(G_0(t)\) be the
restriction of \(G(t)\) to the central thickness. Its filtration
has layers \(F(t-j)^{N_j}\), \(0\le j<n\). Let \(W\subset
H^0(G_0(t))\) be the image of the sections lifting over the
entire period jet. Filter \(W\) by normal order and denote by
\(W_j\) its leading sections in degree \(j\). Thus
\[
       W_j\subset H^0(S,F(t-j))\otimes
                          \operatorname{Sym}^j K^p .
\]
Then
\[
              \sum_{j=0}^{n-1}\operatorname{codim} W_j
                     \ \le\ \sum_{j=0}^{n-1}N_j h^1(S,F(t-j))
                     \ \le\ B{n+p-1\choose p}.                      \tag{3}
\]

Here is why the two losses need only be counted once.
When adding a layer \(L_j\) to the preceding restriction,
let \(a_j\) be the rank of the connecting map from sections
of the preceding restriction into \(H^1(L_j)\). The gain
in sections is \(h^0(L_j)-a_j\). The increase in first
cohomology is **at most** \(h^1(L_j)-a_j\).
Consequently the loss in sections on the whole central
thickness, plus its remaining first cohomology dimension,
is bounded by the sum on the right of (3).
Next take a minimal finite free complex for the perfect direct
image over the principal period ring. It exists by projectivity
and flatness, and cancellation of unit differential entries.
There is no negative term. Its first two ranks are the two
central cohomology dimensions by base change. Smith form of
the first differential shows that the extra loss of sections
in passing to \(W\) is at most the remaining first cohomology
dimension. Finally \(\sum\dim W_j=\dim W\). This proves (3)
regardless of the order \(h\). The Smith argument can fail
over several parameters, which is why a single period line
is used.

## A determinant surviving the normal variables

For \(0\le j\le\lfloor t/2\rfloor\), view \(W_j\) as sections
polynomial in \(p\) normal variables. Suppose they fail to span
rank \(r\) at the generic point of
\(S\times\mathbb P^{p-1}\). Their size-\(r\) determinants are
then zero polynomials. At every numerical normal direction
the evaluated subspace has rank less than \(r\) at the generic
point of the surface. Choose \(N_j\) directions whose evaluations
are an isomorphism on homogeneous polynomials of degree \(j\).
Such a list exists over any infinite field since the evaluations
span the dual. Evaluation places \(W_j\) inside the direct sum
of the deficient spaces. With \(k=t-j\) the preceding bound
gives
\[
                      \operatorname{codim} W_j
                          \ \ge\ N_j H(t-j)^2/4
                          \ \ge\ N_j Ht^2/16 .
\]
Summing over the stated interval would contradict (3) by (1).

Thus for some such \(j\) one can choose \(r\) leading sections
with nonzero determinant polynomial. Lift the corresponding
sections of \(W\) to the full period jet. On its center their
determinant has nonzero leading coefficient in degree \(rj<n\).
Multiplication in the associated graded is ordinary polynomial
multiplication up to degree \(n-1\), by regularity of the
surface equations. This proves the claim.

[Check 250](receipts/250_normal_rank.json) verifies the two
dimension margins, the telescoping bound, homogeneous evaluation
including repeated-direction faults, and the normal order of a
determinant that vanishes everywhere on the reduced surface.
