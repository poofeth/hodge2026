# A positive determinant survives restriction without a twist condition

Normalize slopes on each variety by its top power of \(\theta\).
For a rank \(r\) bundle of zero degree write \(M\) for its maximal
slope and \(M^*\) for that of its dual.

## The fourfold

Use the lifting hypotheses for an ambient three-term complex in
[the outer term test](END_TERMS.md), with cohomology \(V\) of
character \(5+bZ|_X,\ b>0\) on the fourfold. There is no size
hypothesis on the three terms in the following inequalities.
At the center some \(1\le j\le4\) satisfies
\[
           M\ \ge\ 1/j,\qquad M^*\ \ge\ 1/(5-j).
\]
In particular both are at least \(1/4\), one is at least \(1/2\)
and \(MM^*\ge1/6\). Under the upper bounds of the outer term test
with \(d<1\), both are at least \(1/3\).
This removes the numerical condition \(4d-2<t\) for the slope
conclusion there. Ext comparison is still needed when it is used
to obtain the ambient lift. The proof works with the given
period branch, without a lift of the individual maps.

Take the section of [the two-half test](HALVES.md). On a
neighborhood of \(X\) the complex is a bundle \(G\) in degree
zero. Its restriction in the chosen orientation is \(V'\), equal
to \(V\) or its dual. We have a nonzero section of
\(\Lambda^k G'\otimes L^{-1}\) with \(k=1,2\) and
\(c_1(L)=m\theta+n h_i,\ m\ge1\). It is nonzero on the bundle
locus by the local cohomology argument there. At \(k=2\) it may
be taken generically decomposable. Indeed the construction starts
with a determinant, and the Plucker equations are closed under
specialization. Alternatively, if its square is nonzero take
that square instead. It is a section of the fourth exterior power
with \(2L\) in additive notation, hence decomposable. Under the
bounds \(d<1\) this alternative is impossible even on the ambient
open set. It would give a dual line section with polar degree at
least two, excluded by the argument in degrees \(-1,0\) of
[the outer term proof](END_TERMS.md). In that range the original
choice has \(k=2,m=1,n=0\).

Take the order \(l\ge0\) of vanishing of the decomposable section
along \(X\). It is finite by separatedness of the ideal powers at
the generic point of \(X\). Its leading term is a nonzero section
with the extra factor
\[
            \operatorname{Sym}^l(\mathcal I_X/\mathcal I_X^2).
\]
For the twelve equally polarized cuts with a common line, this
is a tuple of sections with extra twist \(-lt\theta\). Evaluate
the homogeneous polynomial on a general constant vector in the
twelve coordinates. The result still satisfies the Plucker
equations, since the term of order \(2l\) in each quadratic
equation is exactly its value on the initial polynomial. It is
nonzero for some vector. If the cutting lines differ by flat
twists, use a monomial of lexicographically largest exponent with
nonzero coefficient among the order \(l\) terms. Its doubled
exponent in each equation comes only from its own square and the
products within that coefficient, so the same conclusion holds
with an extra flat twist. An arbitrary mixed coefficient need not
work.

Saturating the resulting rational plane or line gives a subsheaf
of \(V'\) of the indicated rank with determinant degree at least
\(m+lt\). The integral of \(h_i\theta^3\) on \(X\) vanishes by
its ambient trace. For a subsheaf of the dual use its annihilator.
For either orientation this gives a rank \(j\) subsheaf of \(V\)
and a rank \(5-j\) subsheaf of \(V^\vee\), both of degree at least
one. This proves the assertions. In particular if
\(4\max(M,M^*)<1+t\) the original nonzero decomposable section
already restricts nontrivially. The normal term argument applies
to a section on any open neighborhood of the complete intersection.

## Surface neighborhoods on the product

For the [test with \(N_n\) on the product](SURFACE_TUBE.md), fix
rank \(2\le r\le4\), first class zero on \(S\), and
\(\eta_2=aZ,\ a>0\). At every sufficiently high order there is a
nonzero generically decomposable section of
\[
       \Lambda^j(E_n|_S)\otimes(\Theta^{-m}\otimes P)|_S ,
        \qquad 1\le j<r,\quad m\ge1,\quad P\in\operatorname{Pic}^0(B)
                                                                    \tag{1}
\]
**provided the sequence has bounded \(M\)**. The two slope bounds
\[
             M\ge1/j,\qquad M^*\ge1/(r-j)
                                                                    \tag{2}
\]
for some such \(j\) hold at sufficiently high orders even without
the boundedness assumption. Rank two has the much stronger
[polar line bound](POLAR_LINE.md). Here is the proof for ranks
three and four.

Follow the passage in that bound to an ordinary bundle on an
open set and to nearby analytic periods. With \(s\) generators of
the coherent presentation, use the minors of size \(s-r+1\).
The kernel of the dual map is reflexive on every fiber and agrees
with the dual bundle off codimension three. At the dense
rationally transported periods it is unstable by [the rank-four
theorem](FOUR_HULLS.md), after pulling back by a polarized
isogeny. Take the determinant of a positive-slope saturated
subsheaf of rank \(j'\). On the bundle locus this gives a
generically decomposable section in the appropriate exterior
power of the dual. The determinant maps into a sum of polar lines
of exponent \(j'k\) by the exterior power of the dual presentation
used in the rank-two proof. The maps extend across codimension
two into this ambient sum. The same eigenvalue bound as there,
with \(j'k\) in place of \(k\), leaves only finitely many possible
classes. Discard the nonpolar Hodge loci in choosing the dense
periods. We obtain sections with classes \(m\theta,\ m\ge1\).

The nonvanishing can be carried to the central surface even if
the direct restriction of the sections vanishes. Choose smooth
nearby complete intersections missing the deleted sets and on
which the maps stay nonzero, and approach \(S\). Keep the rank
and \(m\) fixed along a subsequence and take a limit of flat
twists. Nonzero decomposable sections form a closed **existence**
condition. Locally compute the relative sections by a finite
complex of vector bundles in nonnegative degrees and projectivize
the kernel of the first map inside the projective bundle of the
first term. Impose the exterior quadratic equations on the
universal section. Equivalently one may twist those equations
into a generated bundle with higher vanishing to get finitely
many equations on coordinates. The projection is proper. On
the central surface pass to the complementary exterior power
of the original bundle using its flat determinant, which comes
from the ambient torus by weak Lefschetz. Thus (1) holds on that
surface.

If the starting sequence failed (1) at arbitrarily high orders,
impose this absence on the central chart of the countable
system in the surface proof. This uses open conditions by the
same projective description and properness of the flat line
parameters. The preceding conclusion would contradict the
retained absence. This proves (1) for the stated bounded sequences.
Saturation and duality give (2). Failure of (2) for every \(j\)
would give a bounded subsequence since \(M^*\ge M/(r-1)\).
Thus (2) needs no prior bound.

In the extra case where at very general periods all semistable
factors in a refined slope filtration of the reflexive hull have
rank one, a stronger necessary bound holds. If their first classes
are \(m_i\theta\), then
\[
        \tfrac12\sum_i m_i^2\,\theta^2-a Z
\]
is effective by the double-dual defects. By [the simple-period
bound](EFFECTIVE_ENDPOINT.md) this forces \(\sum m_i^2>8a\).
With zero total, \(\sum m_i^2\le r(r-1)(\max m_i)^2\), by
concentrating the negative degree on one factor. This last
calculation gives a bound on that filtration in either dual
orientation. It requires the additional rank-one hypothesis.

[Check 231](receipts/231_determinants.json) gives the slope pairs,
the mixed-coefficient fault and examples saturating the numerical
line estimate. All these bounds are finite. They do not prove
divergence and they do not impose the ambient restriction
hypotheses on arbitrary fourfold bundles.
