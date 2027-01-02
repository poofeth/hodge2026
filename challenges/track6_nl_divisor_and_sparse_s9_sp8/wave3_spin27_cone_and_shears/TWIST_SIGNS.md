# Four moments of the middle term without lifting any maps

Let \(X\subset B\) be the smooth fourfold cut out by the twelve
divisors of class \(t\theta\). Suppose a monad on \(X\) has terms
\(A,E|_X,C\) and cohomology of character \(5+bZ|_X,\ b>0\).
Only the middle bundle must come from the product. For a bundle
on \(X\) write
\[
       q_j(D)=j!\frac{\int_X\operatorname{ch}_j(D)\theta^{4-j}}
                              {\int_X\theta^4},\qquad 0\le j\le4.
\]
Put \(U=A\oplus C\) and \(R=5+q_0(U)\). A necessary inequality
whenever \(E,E^\vee\) have [upper exponents](SMALL_PUSH.md) at
most \(d>0\) is
\[
            R d^4+12d^2\left(q_2(U)-\frac{16b}{5}\right)
                          -13q_4(U)\ \ge\ 0 .                        \tag{1}
\]
These are bounds on the coresolutions through degree fifteen on
a common multiplication cover, in units of the pulled-back
polarization. They pass to extensions and direct summands for
the vanishing argument below.

Suppose \(d\le1\) and the two outside characters are sums of
\(e^{u\theta}\) with integer \(u\), including any flat twists.
Then (1) at one gives
\[
                     5+\sum_u(1-u^2)(1+13u^2)\ \ge\ 192b/5 ,        \tag{2}
\]
counting ranks. For \(d<1\) the inequality is strict, since the
left side of (1) as a polynomial of \(d^2\) is strictly convex,
nonpositive at zero and nonnegative at the original bound.
For \(b\ge1/2\) this excludes **all nonzero integral outside
twists**, irrespective of their number, and requires at least
\(\lceil192b/5-5\rceil\) flat ranks in the mixed case. Add at
least 159 to that number for every rank with \(|u|\ge2\).
The tower has a positive integral coefficient. More generally
\(2b\) is integral for this character on \(X\). Integral weak
Lefschetz gives primitive image in degree four, by applying
injectivity also with finite coefficients. The entries of
\(-bZ=c_2\) include \(2b\) on a coordinate two-torus.

## An exact finite test for the projected moments

Allow different upper bounds \(D,-L\) for \(E,E^\vee\) with \(L<D\).
On \(B\) write \(\theta_i\) for the polar classes of the sixteen
elliptic factors. The Euler polynomial
\[
       p(y)=\int_B\operatorname{ch}(E)
                           \exp\left(-\sum_i y_i\theta_i\right)
\]
is affine in each variable separately. Give each \(y_i\) a
rational value strictly above \(D\) or strictly below \(L\).
Let \(k\) be the number above \(D\). On a sufficiently divisible
common multiplication cover twist by the negative diagonal with
these coefficients in pulled-back units. Each polar line in the
coresolution has strictly negative degree on at least the \(k\)
indicated axes. Kunneth gives vanishing below \(k\). The final
locally free cokernel has complex degree sixteen, so the same
vanishing holds for the twisted bundle. Use its dual on the other
\(16-k\) axes and Serre duality. Cohomology is confined to degree
\(k\). Riemann-Roch on the cover gives \((-1)^k p(y)\ge0\) since
the extra covering degree is positive. Passage to the boundary is
by continuity.

For a corner \(x\in\{L,D\}^{16}\), let \(\bar x\) have all its
coordinates switched, and put
\[
                m_x=\frac{(-1)^{\#\{i:x_i=L\}}p(\bar x)}
                                      {(D-L)^{16}}\ \ge\ 0 .
\]
Interpolation at the corners gives the identity
\[
                  p(y)=\sum_x m_x\prod_i(x_i-y_i).
\]
In particular the masses sum to \(R\). On the diagonal, compare
coefficients using \(\int_B\theta^{16}=16!\) and
\([X]=t^{12}\theta^{12}\). The first five moments are
\[
  q_j(E|_X)=\sum_{k=0}^{16}M_k
            \sum_{i=0}^j\frac{\binom{k}{i}\binom{16-k}{j-i}}{\binom{16}{j}}
                                 D^i L^{j-i},
   \qquad M_k=\sum_{\#\{i:x_i=D\}=k}m_x .                              \tag{3}
\]
The test with seventeen nonnegative masses is exact for the
projection of these polynomial sign constraints to the indicated
moments. Given such masses, equal weights within each group give
a polynomial satisfying all the signs. Neither this sufficiency
nor the interpolation asserts existence of a bundle.

## The symmetric inequality

For \(D=d,\ L=-d\), divide the moments by \(d^j\). On the group
of \(k\) positive signs the linear combination with coefficients
\((1,0,12,0,-13)\) in (3) equals
\[
                          k(16-k)(8-k)^2/210 .
\]
It vanishes at \(0,8,16\). Among combinations
\((1,0,c,0,-1-c)\), \(c=12\) is the largest permissible
coefficient by the balanced group, whose second and fourth
entries are \(-1/15,1/65\). The diagonal pair entries of \(T(Z)\)
are 6 on the eight same-spatial-index pairs, 4 on the 56
different-index pairs of the same color and 2 on the remaining
56. This follows from the block projectors in
[the trace formula](TRACE_BOUND.md). Their sum is 384, so \(bZ\)
contributes \(-384b/\binom{16}{2}=-16b/5\) to the second moment.
The required fourth moment of the output is zero. This proves (1).

[Check 233](receipts/233_twist_signs.json) tests the seventeen
values, both coefficient failures, the integral penalty and a
nonconstant interpolation where omitting the corner switch changes
the moments. The test uses just the signed character identity.
It applies even before finding maps with zero product.
