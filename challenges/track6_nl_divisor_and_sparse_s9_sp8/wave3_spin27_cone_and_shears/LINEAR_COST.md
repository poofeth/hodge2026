# Linear normal order and a fourth power in the period estimate

The [one-pole calculation](ONE_POLE.md) improves both the
[quadratic surface cost](SLOPE_COST.md) and [the single-jet
alternative](ORDER_BOUND.md). The improvements apply to
arbitrary fixed rank. The second addresses the original joined
representatives, even though it uses only their point jets.

## Surface statement

Use the relative complete intersection surface and polar unit
\(L\) of [the normal count](NORMAL_RANK.md) on the fourfold or
sixteenfold. Fix a rank \(r\) and central second character
\(\alpha Z+\beta\theta^2\), \(\alpha\ne0\), with rational
coefficients, restricted in the fourfold case. It suffices
to work along the generic line of
[the supported period test](SUPPORTED_PERIODS.md). Suppose
over the period jet of length \(h\) there is a bundle \(G\)
of rank \(r\) and trivial determinant on the \(n\)-th normal
neighborhood. Use either ideal powers or separate powers. Require
the second character with ambient forms on the neighborhood of
order \(n-1\) to be the restriction of an ambient class on the
jet with that prescribed central value. This holds for the
restriction of the given ambient K-class.

Let \(M\) be the maximal slope on the reduced central surface,
in units of \(L\). The second Chern number there is fixed by
the character. With \(d=4,16\) the following implications hold
for fixed positive constants \(C_1,C_2\):
\[
 \boxed{\quad
   n\ge C_1(1+M),\qquad \log h>C_2(1+M)^d
     \quad\Longrightarrow\quad
                  \text{the ordinary class criterion}.\quad}         \tag{1}
\]
For the first inequality use the explicit
\(n_0(M)\) of (2) in [the normal count](NORMAL_RANK.md)
instead if desired. For the second use (3) in
[the period return](SUPPORTED_PERIODS.md) at
\[
                   t=\left\lfloor\frac{n_0(M)-4}{3r}\right\rfloor,
                       \qquad m=rt .
\]
Indeed restrict to the ideal power of order \(n_0(M)\).
The normal count provides \(r\) sections with nonzero
central determinant on that neighborhood. Apply
[the one-frame formula](FRAME_POLE.md) with \(3m+4\le n_0(M)\).
The change to the projected character is a known polar square
and the primitive coefficient is unchanged. The period return
proves (1) since \(m=O(1+M)\). No compatibility of the bundles
between orders is used.

If the ordinary criterion fails, every such bundle satisfies
\[
                  1+M\ \ge\ \min\left\{\frac n{C_1},
                         \left(\frac{\log h}{C_2}\right)^{1/d}
                                                     \right\}.       \tag{2}
\]
For a bundle given on the fixed normal thickness over the
**entire period ring**, the second term can be discarded.
Thus **any sublinear slope growth in the normal thickness**
would suffice. Under failure of the ordinary criterion the
linear growth of [the moving-point examples](RECTANGULAR.md)
is sharp in order among all fixed-rank bundles meeting these
conditions, with no point or presentation assumption.
The implication is conditional, unlike the result on general
central configurations in [the point cost](POINT_COST.md).

## The original rank-five lifts

On the fourfold take \(M_X\) to be the central maximal slope
in the fixed units of \(L\). Over a jet one can restrict the
bundle to a surface of **any** required normal order. Use
two sufficiently general members of \(|L|\) at the center,
then lift their equations to the jet. The complete intersection
and flatness conditions hold by regularity on the center.
The two restriction steps give
\[
              M\le
         \sqrt{625 M_X^2+24|\delta|},
              \qquad
              \delta=\frac{\int_X c_2(V)c_1(L)^2}{\int_X c_1(L)^4}.
\]
Indeed the initial spread is at most \(5M_X\), and the
[one-step inequality](LIFTED_FRAMES.md) changes its squared
bound \(R\) to \(5R+4|\delta|\). The normalized second Chern
number remains the same. All constants on the surfaces used
here are independent of their choice since their intersection
numbers and canonical classes are fixed. They are auxiliary
cuts, absent from the final pole equations on the fourfold.

For any rank-five bundle with the specified full class
\(5+y_h|_X\) on \(S_h\), or just the corresponding determinant
and central second character on its point jet, we obtain
\[
                \boxed{\quad\log h>C(1+M_X)^4
                   \quad\Longrightarrow\quad
                     \text{the ordinary class criterion}.\quad}      \tag{3}
\]
Restrict to the generic line first. Its central slope is
unchanged by field extension, as follows also from the Quot
test for subsheaves over an algebraically closed field.
Equation (1) now gives (3). The same proof on the product
gives exponent sixteen with a different constant, by applying
the fixed number of restriction steps there.

In particular a subsequence with \(M_X=o((\log h)^{1/4})\)
suffices. Failure of the ordinary criterion would instead
force \(M_X\ge(\log h/C)^{1/4}-1\) for **all** representatives,
including those on the joined bases. The degree cost in this
argument is an upper bound from a scalar presentation of the
equations. No sharpness is claimed for the period exponent.

By [the Gaussian projector](GAUSSIAN_PROJECTOR.md) the ordinary
criterion gives bounded point-jet representatives in rank five
after a possible fixed multiplier. It also gives the desired
seven-variable rational algebraic class. It need not give the
ordinary K-classes specified over the seven full branches.
Neither the criterion nor divergence of all the joined
representatives has been established unconditionally here.
The known [interleaved construction](INTERLEAVE.md) has a
positive line and no proved upper bound meeting (3).

[Check 251](receipts/251_linear_cost.json) verifies the restriction
constants, the two-order minimum, the normal cost and the
polynomial exponent. It distinguishes the fixed-thickness and
single-period-jet conclusions.
