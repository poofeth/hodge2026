# One quadratic function detects finite signed support

The two matrix tests in [the signed surface proof](SIGNED_SURFACE.md)
can be replaced by **one**. Over a field of characteristic zero, let
\(s:K[z_1,\ldots,z_n]\to K\) be linear. Give \(f\) independent coefficients
\[
              f=c+\sum_i l_i z_i+\sum_{i\le j}q_{ij}z_i z_j .
\]
Form the series
\[
   R(u)=\exp\left(-\sum_{k\ge1}s(f^k)u^k/k\right)
          =\sum r_j u^j.
\]
Then \(R\) is rational in \(u\) over the field of these parameters if and
only if \(s\) is a finite signed sum of evaluations with integer weights
at geometric points, invariant under Galois. If
\((r_{1+i+j})_{i,j\ge0}\) has rank at most \(D\), the total positive and
total negative weights in absolute value are **each** at most \(D\).
Conversely those two inequalities give that rank bound.

## Why degree two suffices

For a signed configuration the formula is a product of
\((1-u f(w))^{n_w}\). After reducing a rational series with \(r_0=1\),
the rank of this matrix is exactly the larger of the two degrees. Indeed
a bound \(D\) on degrees gives a forward recurrence of length \(D\) on
the sequence \(r_1,r_2,\ldots\), padding the denominator with zeros.
Conversely the span of these shifted sequences is stable under shift,
and its dimension bounds the order of an annihilating monic polynomial.
This yields both degree bounds by multiplying out the recurrence.

For the other direction factor \(R\) over an algebraic closure of the
parameter field and take the logarithmic derivative. This gives
\[
                    m_k=s(f^k)=\sum_a n_a\lambda_a^k,\qquad k\ge1
\]
for distinct nonzero \(\lambda_a\) and nonzero signed integer \(n_a\).
All coefficient derivatives extend uniquely to this algebraic closure.
For \(k\ge2\) we have
\[
       \partial_c m_k=k m_{k-1},\qquad
       \partial_{l_i}\partial_{l_j}m_k=k\partial_{q_{ij}}m_{k-1}.
\]
Use \(\partial_i\) for \(\partial_{l_i}\). The first identity gives
\(\partial_c\lambda_a=1\). The second, divided by \(k\), gives
\[
  0=\sum_a n_a \lambda_a^{k-2}
       \left((k-1)(\partial_i\lambda_a\,\partial_j\lambda_a
                    -\partial_{q_{ij}}\lambda_a)
                       +\lambda_a\partial_i\partial_j\lambda_a\right).
\]
The sequences \(\lambda^j,j\lambda^j\) for distinct nonzero \(\lambda\)
are independent. Their generating functions have separate simple and
double poles. Thus for each \(a\)
\[
     \partial_i\partial_j\lambda_a=0,\qquad
     \partial_{q_{ij}}\lambda_a=\partial_i\lambda_a\,\partial_j\lambda_a .
\]
It follows by differentiation that \(w_{ai}=\partial_i\lambda_a\)
is constant in all coefficients, including every quadratic coefficient.
Hence \(w_{ai}\in\overline K\). For example the minimal polynomial of
a constant in an algebraic extension has constant coefficients by
differentiating its monic equation. Thus \(\lambda_a=f(w_a)+b_a\).
The Euler equation for homogeneity \(E m_k=k m_k\) gives
\(E\lambda_a=\lambda_a\), so \(b_a=0\).
Comparing coefficients of powers of the linear part gives every value
of \(s\), including \(s(1)\) from the constant parameter in \(m_1\).
If the sum was empty all these values are zero as well.
Uniqueness follows by interpolation. This proves the test.

There is a reason to retain the quadratics. Prescribe
\(s(x^i y^j)=2\delta_{ij}/\binom{2i}{i}\). On each affine linear form
\(c+l x+m y\) the series is \((1-cu)^2-lm u^2\). Yet the matrix
\((s(x^i y^j))\) has infinite rank. [The preceding check](receipts/202_signed_surface.json)
includes this example.

## A condition directly on the jets

In [the signed setup](SIGNED_SURFACE.md), suppose the **signed** central
cycles have positive and negative degrees bounded, after cancelling
common components. This holds automatically if one fixes the central
supported class as in [the compatible construction](FIXED_SUPPORT.md).
Replace the hypothesis on total cohomology lengths by the vanishing of
all \((D+1)\)-minors of the single matrix above for the generic quadratic
on the generic affine plane chart, at arbitrarily high orders for one
fixed \(D\). These vanishings are required as polynomial identities in
the parameters with the nilpotent coefficients retained. A bounded
length in the earlier proof implies them by the determinant formula,
even for a nonminimal complex after passing to the minimal one.

The same conclusion follows. Use the two central tuples for the reduced
signed cycle. They define sections over the whole plane. Indeed on each
chart every surface is finite over the plane, so its generic coordinates
are integral and the invariant coordinates extend by normality. The
countable equations in the previous proof now need just the new minors,
the ideal equations and the center. Over the resulting field the
calculation above gives finite signed support directly. The extension
and return argument applies unchanged.

For a fixed sequence of complexes one may even specialize the coefficients
of \(f\) in \(\mathbb C\) outside a countable union of proper closed
sets. A nonzero minor as a polynomial has some nonzero scalar coefficient
after expanding the base order and plane coordinates. Exclude its zero
set for each minor and order. This choice can depend on the sequence.

[Check 203](receipts/203_quadratic_moments.json) tests the recurrence
starting at index one, the two derivative identities, the confluent
Vandermonde calculation and the fault of applying only the linear test.
