# A finite test on a single ray

Let \(D=\bigoplus_i D_i\otimes V_i\) be a sum of pairwise nonisomorphic stable hyperholomorphic bundles with multiplicity spaces on the marked Gaussian torus. Use the normalization of [the trace proof](TRACE_BOUND.md). Let
\[
 A=g(a),\qquad a\in\mathbb R^7
    \text{ with entries linearly independent over }\mathbb Q,\qquad o=o_A.
\]
A constant rescaling of the period parameter absorbs the Chern normalization. Put \(n=\sum\dim V_i\), counting multiplicities with no factor of the bundle ranks.

**Finite ray criterion.** Suppose one can solve the equation
\[
        x(t)^2=-t o \pmod {t^h},
         \qquad x(t)\in\operatorname{Ext}^1(D,D)[t],
         \qquad h\ge\max(2,n).                                        \tag{1}
\]
The constant term need not vanish. Then one can solve **exactly**
\[
                          b^2=-o
\]
on the same multiplicity spaces. If one \(D_i\) present is nonflat, this gives a stable hyperholomorphic solution with nonzero second character on the full seven-direction ray. In particular it suffices to have one ordinary lift modulo \(t^h\) starting from **any filtered extension** of these bundles on the indicated graph. This last implication uses the [filtered calculation of Wave 2, Section 2](../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md). Its finite-order form is obtained by stopping the successive gauge changes at \(h-1\).

Thus the precision sufficient for the test does not depend on the number of arrows, the sizes of their Ext spaces, or bounds on the entries. There is no hypothesis of a family in all seven directions, of a prescribed grading of the extension, or of an a priori weight inequality.

## Proof for one free module

Use the weights \(\theta_i=\operatorname{tr}_{D_i}\Lambda o(D_i)\) and write \(\theta(W)=\sum\theta_i\dim W_i\). The coefficient of \(t\) in (1) is a sum of the two products of odd entries, in opposite orders. Tracing against any even central word gives zero. Thus \(\operatorname{tr}o=0\) and
\[
              \theta(V)=0,\qquad
                 \mathcal Q(o)=-\nu_2(o o^\natural)=0 .                \tag{2}
\]
Here \(o^\natural=o\). The same trace against the translation words of either parity gives \(N_A\operatorname{ch}(D)=0\). For an odd word, moving the first odd entry around the trace and then past that word again gives the required minus sign.

Work over the power series ring \(R=\mathbb C[[t]]\) and its field of fractions. Lift \(x\) polynomially to \(R\). Among changes of bases \(g_i\) over the field with **all** coefficients of \(gxg^{-1}\) integral in \(R\), minimize
\[
                          \sum_i\theta_i\,v_t(\det g_i).               \tag{3}
\]
There is such a minimum, with all elementary divisors having exponents between zero and \(n-1\). To prove this, put \(g=k\operatorname{diag}(t^{d_l})l'\) by Smith reduction separately at each vertex, where the two outside factors are invertible over \(R\). Work in the basis after \(l'\). This still satisfies (1), since the central \(o\) commutes with all these changes.

If consecutive distinct exponents have a gap of at least two, take all slots \(W\) on the high side. The entries from these slots to the low ones were divisible by \(t^2\) before the diagonal conjugation, by integrality afterward. Trace the coefficient of \(t\) in (1) on \(W\). Cross terms are zero in this coefficient and internal terms cancel by cyclicity. Thus \(\theta(W)=0\). Lowering that entire high side until the gap is one keeps integrality and (3) unchanged. This argument applies to every gap. A common shift to minimum zero costs nothing by (2). There are now only finitely many possible values of (3), and the identity is admissible. This proves the claim.

Choose such a minimizing \(g\). The error in (1) after conjugation is divisible by \(t^{h-(n-1)}\), so reduction of \(gxg^{-1}\) gives an arrow system \(f\) with
\[
                       f^2=0,\qquad
           \theta(W)\ge0\quad\text{for every invariant } W.            \tag{4}
\]
Indeed when \(W\) is invariant after reduction, the entries out of it are divisible by \(t\). Multiplying the \(W\) coordinates by \(t\) keeps integrality and changes (3) by \(\theta(W)\). This establishes the sign in (4).

## From weak inequalities to a full solution

Take the direct sum of the factors of (4) stable for the weights. For clarity, cut at any proper invariant family of weight zero and iterate on that family and its quotient. The weak inequalities descend to both since the weight removed is zero. The resulting diagonal arrow systems still have square zero. Every factor has total weight zero and strict inequality on nonzero proper invariant families. Use [the weight minimization](GRADING.md) on each to get
\[
                    \Lambda\{f,f^\natural\}=\Lambda o .
\]
This equality uses the stable weights alone. The uncontracted equality now follows on their **sum**. Indeed \(\{f,f^\natural\}-o\) is primitive. Its \(\mathcal Q\) is zero by cyclicity, the square-zero condition and (2). The primitive norm identity makes it zero. This argument requires no sign assumption on the separate \(\mathcal Q(o)\)'s.

Consequently \(b=f-f^\natural\) has the required square. It is irreducible on each factor, by the orthogonal splitting argument in [the grading proof](GRADING.md). The character on each factor is killed by \(N_A\) by cyclicity in the exact equation. The real rational independence in the chosen direction gives all seven lowerings, by [the one-ray argument](DIRECTIONS.md). In particular the first character is zero and the second is a nonnegative multiple of \(Z\). On a factor containing a nonflat bundle the coefficient is positive by curvature energy.

For the conclusion on the marked Gaussian fiber, the same \(f\) on this last factor stays strictly stable for nearby real weights, since there are finitely many possible dimensions. The total trace and quadratic requirements hold in every direction by full horizontality. Take a nearby rational \(a'\), apply the weight minimization again and use [the rational return](RETURN.md). In the first marking the real graph operator has off-diagonal blocks given by \(g(a')\) in the paired coordinates and its conjugate in ordinary coordinates. It is rational on the marked real lattice up to denominators, has square \(|a'|^2 I\) and is infinitesimally symplectic. Thus \(1+sR\) for this operator \(R\) is a polarization similitude of factor \(1-s^2|a'|^2\). Its normalization is an exponential in the direction and its conjugate and fixes \(Z\). This is precisely the return calculation with \(|a'|^2\) in place of 50. The small rational parameter, pullback and stable factor argument there give the stated stable solution. No assertion about stability of the original filtered extension is needed.

## The precision loss

The exponent \(n-1\) is the maximum loss in the displayed Smith argument. It is not claimed to be necessary for the existence conclusion. For a chain of nonzero scalar entries facing in one direction and reverse entries divisible exactly by \(t\), a diagonal change can be forced to have the entire range by (3). A single omitted far entry of order \(h\) can then appear in order \(h-n+1\). The [independent check](receipts/179_finite_ray.json) tests the minimization, the gap argument and that loss. Dropping the first-order equation permits weight to cross an arbitrarily large gap in a test with \(x=0\). The test with a far error is a check of precision only.
