# A square root bound for the cost of sections

Assume the setup of [the finite neighborhood test](FINITE_TUBE.md)
with \(F=G|_S\) and take \(\rho\ge1\) such that \(F(\rho)\)
is generated. Let
\[
                   C\ \ge\ \sum_{j\in\mathbb Z}h^1(S,F(j)).
\]
Upper semicontinuity and uniform Serre vanishing with duality in
a family make this a finite condition on bounded central charts.
The finite test still implies the same ordinary class if
\[
                         n\ \ge\ 4r(\rho+2\sqrt C)+d+p-1.            \tag{1}
\]
Both constants \(\rho,C\) are fixed at the specified normal
thickness as the period jets vary. The simultaneous-family case
over \(A\) is included. The improvement from \(C\) to \(2\sqrt C\)
uses different arguments on curves and on entire surface fibers.

## The sum of the losses

Work with the blowup in the finite test over the geometric generic
period. Put
\[
  a=\max\{m\ge0:\tbinom{m+1}2\le C\},\qquad
  b=\max\{m\ge0:\tbinom{m+1}2\le C+\tbinom{a+1}2\}.
\]
Thus \(a\le b\le2\sqrt C\). Set \(T=\rho+b\). Use pairs
\[
          t=\rho+a,\ldots,\rho+b,\qquad N_t=n-T+t .
\]
Each \(N_t\) is large enough for the fraction argument at twist
\(t\), since \(n\ge4rT+d+p-1\). Use the first \(N_t\) layers
of the given bundle.

First take the generic point of the parameter space
\(\mathbb P^{p-1}\). Let \(K_t\) be the first cohomology of
the pulled-back bundle on \(D_{N_t}\) at twist \(t\) on this
fiber. Let \(u_t\) denote the codimension of its space of
restricted sections in \(H^0(S,F(t))\), also over this field.
Here \(S,F\) mean the current surface and bundle. The divisor
sequence has kernel at step \(t\) equal to the previous bundle,
since the parameter line becomes constant. Thus
\[
                u_t\le\dim K_{t-1}-\dim K_t+h^1(S,F(t)).
\]
The first term at the initial step uses \(N_t-1\) layers and
twist \(t-1\). Its dimension is bounded by the sum of the
first cohomologies of the successive layers, all at strictly
smaller twists than the initial one. Summing gives
\[
                    \sum_t u_t\le \sum_{j\in\mathbb Z}h^1(S,F(j)).
\]
Comparison with the original center may cost additional sections
at each \(t\). Write \(e_t\) for the decrease from the central
\(h^0(F(t))\) to the geometric generic one. As in the finite test
it is at most the corresponding decrease in \(h^1(F(t))\).
Therefore
\[
                         \sum_t (u_t+e_t)\le C.                       \tag{2}
\]
But \(\sum_t(t-\rho+1)=\binom{b+2}2-\binom{a+1}2>C\).
Choose one \(t\) for which \(u_t+e_t<t-\rho+1\).
The specialization and curve argument of the finite test shows
that these sections generate off finitely many points on the
generic surface fiber.

## The other divisors

We do not apply (2) at a parameter divisor. Quotients of torsion
modules over a discrete valuation ring can lose a generator at
many steps without a corresponding decrease in the number of
generators of the parent module.

Instead use the one-twist calculation of the finite test.
At the generic point of any parameter divisor the loss in the
image in sections of \(F(t)\), including the central specialization
cost, is at most \(C\). To fail over the **entire surface** requires
at least
\[
                     \binom{t-\rho+2}{2}\ge\binom{a+2}2>C
\]
conditions. Indeed choose a missed generic quotient line, a
section in degree \(\rho\) hitting it, and all monomials of
degree \(t-\rho\) in three linear forms defining a finite
projection of \(S\) to the plane. Their images are independent.
The specialization argument retains whole-surface rank failure
by the same dimension test. This excludes the other divisors.
Thus the two frames exist on \(D_{N_t}\) at this one twist,
and the rest of the fraction proof applies.

[Check 240](receipts/240_telescope.json) tests the finite window,
174,040 cohomology transitions and the discrete valuation example.
One control drops the initial cohomology group in the sum, which
would give an invalid estimate.
