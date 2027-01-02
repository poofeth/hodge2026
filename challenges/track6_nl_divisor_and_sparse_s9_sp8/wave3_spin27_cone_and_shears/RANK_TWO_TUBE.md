# Exact rank two around the surface at every joined order

Use either of the dimensions \(d=4,16\), the polar power \(H\), the surface
\(S\) and the neighborhoods \(N_n\) in [the surface test](SURFACE_TUBE.md).
In what follows \((k)\) means tensoring by \(H^k\). Take one of the
[rank \(d+1\) representatives](INTERLEAVE.md) \(V\) on the joined scheme
over \(S_h\). Its determinant is trivial. The base symbol \(S_h\) here
denotes [the ring with seven branches](TOWER.md), while \(S\) without a
subscript is a smooth test surface in the central fiber.

On an open neighborhood \(U\) of the entire \(S\) over this joined
scheme there is a **rank-two bundle** \(E\) with
\[
            \det E=1,\qquad [E]=2+[V]-(d+1)=2+y_h|_U
                      \quad\text{in integral }K_0(U).                 \tag{1}
\]
The complement in the central fiber has codimension at least three.
In particular (1) holds on the entire \(N_h\) over the point-jet part.
Both on the fourfold and on the product one can thus impose the integral
class right up to the first possible omitted codimension. The maximal
slope of this particular \(E|_S\) is positive and can grow arbitrarily
fast with the order.

## A choice of exponents

Take \(d\) positive integers \(u_i\), their sum \(l\), and \(w>0\) satisfying
\[
                       2w^2=l^2+\sum_i u_i^2 .
\]
For the fourfold use \(a(1,1,1,2)\) and \(w=4a\). On the sixteenfold use
fifteen entries \(a\), one \(4a\), and \(w=14a\).
Choose \(a\) sufficiently large at this particular level. Start with a
general map
\[
                     F:\bigoplus_i H^{-u_i}\longrightarrow V.
\]
On \(S\) its rank drops only at finitely many points, all by one,
by generation and the codimensions two and six of the two rank tests.
Indeed \(V(u_i)\) has sections over the whole joined family inducing all
central sections for large \(a\). The evaluation is onto at each point.
The parameter incidence estimate gives both assertions. It even gives
simple degeneracy for a general choice in characteristic zero, but this
extra property is unnecessary.

Define \(E\) as the cokernel of
\[
   \bigoplus_i H^{-u_i-l-w}\ \xrightarrow{\ (F(-l-w),\,g)\ }\ 
                   V(-l-w)\oplus H^w .                               \tag{2}
\]
The extra row \(g\) of degrees \(u_i+l+2w\) can be chosen nonzero on the
kernel at every one of the exceptional points. Thus (2) has full column
rank along \(S\), and on an open neighborhood. Its determinant calculation
gives the trivial line exactly. On \(S\) it gives
\[
          0\to H^w\to E|_S\to I_T(-w)\to0,                              \tag{3}
\]
where \(T\) is the finite maximal-minor scheme of \(F|_S\). In local
frames a unit minor reduces the remaining relation to two entries having
a common zero in codimension two. They form a regular sequence. This
gives (3) also with the scheme structure, and on each normal thickening
by lifting the regular sequence. In particular \(T\) is locally a complete
intersection. The normalized maximal slope on \(S\), dividing degrees
by \(\int_S H^2\), is exactly \(w\) by (3). Its length is
\[
             w^2\int_S H^2-b\int_S Z.
\]

## The integral equality on the open set

First shrink the open neighborhood by removing the common zeros of three
sections of \(H\) with no common zero on \(S\). Then
\(( [H]-1 )^3=0\) by their Koszul complex. We may also arrange
\[
                    ([H]-1)([V]-(d+1))=0.                             \tag{4}
\]
For this take a relative hyperplane section \(D\) of \(H\) smooth on
the center meeting \(S\) in a curve. Choose \(d\) sections of \(V(k)|_D\)
for a large \(k\) independent of the preceding exponents once \(V\) is
fixed. They can be taken independent everywhere on this curve by the
codimension-two rank test. Remove the remaining failure locus in \(D\).
On the part retained the quotient is its determinant \(H^{(d+1)k}|_D\).
Remove also the common zeros on \(D\) of two sections of \(H|_D\) without
a common zero on the curve. Now \(([H|_D]-1)^2=0\), so
\[
                 [V|_D]=d[H^{-k}|_D]+[H^{dk}|_D]=d+1 .
\]
All choices can be made by global sections, using the relative embedding
and generation after a sufficient twist. The hyperplane is Cartier
by regularity on the center and flatness, shrinking around \(S\) if
needed. Push the equality from \(D\) by its Cartier resolution to get
(4). Any closed subset missed by this \(S\) in \(Y\) has codimension
at least three by the ample complete intersection dimension estimate.

Put \(X=[H]\) for this calculation only. The line part of (2) after (4)
is
\[
              (d+1)X^{-l-w}+X^w-\sum_i X^{-u_i-l-w}.
\]
Its value at 1 is 2. The first two derivatives at 1 vanish by the two
exponent identities. Hence it equals 2 modulo \((X-1)^3\) over the
integers. This proves (1).

## What a bound would mean

For the point-jet problem, the following is equivalent to the ordinary
class criterion. For some fixed integer \(m>0\), on arbitrarily high
\(N_h\) there are rank-two bundles with exact class \(2+m y_h^0\)
restricted there, with a **uniform upper bound on the degrees of their
line subsheaves on the single \(S\)**. One may also require trivial
determinant. Indeed the actual ordinary bundle supplied by
[the Gaussian projection](GAUSSIAN_PROJECTOR.md) gives (2) with just
one fixed \(a\) over \(A\). Conversely (1) on the neighborhoods supplies
[the required Atiyah value](SURFACE_TUBE.md) by additivity. On a smooth
surface every saturated rank-one subsheaf of a bundle is a line, by
depth. This proves the equivalence. It uses no assumption on higher
characters of the rank-two sheaf away from \(S\).

The construction over each joined scheme works unconditionally with
\(m=1\). The return from a bound may change the multiplier and recovers
the exact classes on the point jets. It gives no identification on the
full branches. [The divisor calculation](TUBE_DIVISOR.md) tests a way
of removing the line in (3).

[Check 206](receipts/206_rank_two_tube.json) verifies both exponent lists,
the integral binomial calculations with negative powers, the section
counts and the loss of the integral identity in the next unused degree.
