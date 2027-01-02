# A linear cost for transverse divisor pairs

There is a matching lower order of growth for one class of
[the point constructions](RECTANGULAR.md). On the central thickened
surface start with restrictions of transverse complete intersections
of **pairs** of ample divisors. Over the period jets the points can
move separately, with arbitrary equations. Only the ambient origin
of their K-class is required. If the total class has the indicated
primitive part, the combined degree of the divisor pairs must grow
at least linearly with the normal thickness \(n\). This already
follows from the first-order period directions.

Here are precise hypotheses. Use \(Y=X\) or \(B\) and \(p=\dim Y-2\).
Let \(L=H^v\) be sufficiently ample that \(L-K_Y\) is ample, using
additive notation for lines. Write \(T_i=D_i\cap E_i\) for transverse
intersections of ample divisors coming from the product. Require all
simultaneous intersections of the \(T_i\) to be transverse, including
the expected empty intersections. Require the simple distinct
intersections on the testing surface of [the velocity lemma](VELOCITIES.md).
These are open conditions satisfied for general independent choices in
very ample systems. Put
\[
      b_i\ge1,\qquad b_iL-D_i,\ b_iL-E_i\ \text{globally generated},
          \qquad B_0=\sum_i b_i .
\]
The center of the graphs on the whole normal thickness is the
restriction of the \(T_i\), with nonzero constant weights per component
as in that lemma. Suppose the weighted classes come from ambient
rank-zero determinant-trivial K-classes to first order in **each**
of the seven period directions, and
\[
                    \sum_i e_i[T_i]=aZ+c\theta^2,\qquad a\ne0.
\]
It suffices to know the latter equality on first normal forms since
restriction is injective by [the surface argument](SURFACE_TUBE.md).
Then
\[
          \boxed{\qquad n\le (10p+11) B_0+
                        3(p+1)+6(p+1)^2+2-p .\qquad}                  \tag{1}
\]
The constants here give a sufficient threshold for recovering the
motions. We do not claim optimal constants.

## Why at least one pair cannot move

If all the \(T_i\) moved separately, the first variation of Hodge
type of each product \(D_iE_i\) would vanish in all seven directions
by [the first-order test](DEGREE.md) on the structure sheaf. On \(X\)
the restriction on degree four from the product is injective, including
on the lowered classes, by weak Lefschetz and naturality. The only
possible ambient products are thus in the span of \(Z,\theta^2\),
by [the spin calculation](TRACE_BOUND.md).

In fact an ample product in that span is proportional to
\(\theta^2\). Use the positive Hermitian matrices \(D,E\) of the
two divisors in a unitary frame for \(\theta\). The contraction of the
product is proportional to the identity since the invariant
two-forms are polar. Up to normalization it is
\[
              (\operatorname{tr} D)E+(\operatorname{tr} E)D-DE-ED.
\]
Diagonalize \(D\). At \(i\ne j\) the coefficient multiplying \(E_{ij}\)
is \(\sum_{k\ne i,j}D_{kk}>0\). Thus \(E\) is diagonal too. Their product
is diagonal in the decomposable exterior basis. But any combination
with nonzero coefficient of \(Z\) has a simple eigenvalue on the first
color line, spanned by a full-rank alternating form. Indeed \(Z\) has
[the four eigenvalues](receipts/01_trace.json) \(48,-8,8,0\) with
multiplicities \(1,21,63,35\). The first eigenline is the symplectic
form in the color factor, tensored with the identity in the spin
factor. A simple eigenvector of a diagonal matrix in the decomposable
basis has alternating rank two. This proves the assertion and gives
the contradiction for the sum.

## Separating the components

In the notation of [the velocity lemma](VELOCITIES.md), set
\[
        M=2B_0+2(p+1),\qquad C=3+4B_0+3M,\qquad
        l=1+B_0+(p+1)C .
\]
We first show that ambient \((p+1)\)-forms of twist \(M\) mapping to
zero on all the other \(G_j\) generate \(G_i(M)\) everywhere.

At a point of \(T_i\) take the indices \(j\ne i\) for which the point
belongs to \(T_j\). For each of these indices use two sections cutting
out \(T_j\) to first order there, both of degree \(b_j\). They are the
defining sections times suitable nonvanishing complementary sections
by the definition of \(b_j\). Lift these sections of \(b_jL\) to
the first-order family, possible by Kodaira vanishing since
\(b_jL-K_Y\) is ample. From each lifted section \(h\) make the absolute
one-form
\[
                          u\,dh-b_j h\,du
\]
using a lifted section \(u\) of \(L\) nonvanishing at the point.
It has twist \(b_j+1\) and restricts to a conormal factor along \(T_j\).
Use both such factors in the exterior product. It now maps to zero
in \(G_j\), which permits only one conormal factor. Along \(T_i\) at
the chosen point all the resulting **tangential** differentials are
independent, by simultaneous transversality. There are at most \(p\).

For each other \(j\ne i\) multiply by a section of degree \(b_j\)
vanishing on \(T_j\) but nonzero at the point, available from one of
the defining equations. Fill the remaining exterior slots with
sections of \(\mathcal V(2)\), which is generated. Indeed use
\(u\,dw-w\,du\) for sections of \(L\), lifting the very ample
system. Using \(w=\epsilon u\) supplies the base differential.
Thus we can complete the \(p\) tangents and use any final conormal
covector at the point. The total cost is at most \(M\), and extra
powers can be supplied by a section nonzero at the point. This proves
the generation assertion.

## All the sections of one twist

Set \(K_i=K_{T_i}\), \(B_i=G_i(M)\) and \(J_i=\det B_i\).
The filtration of \(G_i\) has quotients
\(\omega_{T_i},\omega_{T_i}(-D_i),\omega_{T_i}(-E_i)\), by the two
equations and the one base differential. Hence, on \(T_i\),
\[
             J_i=3K_Y+2D_i+2E_i+3ML,\qquad CL-J_i\ \text{nef}.
\]
The determinants of triples of the generating sections above have
no common zero. Choose \(p+1\) linear combinations of these determinants
without common zero, by the dimension bound. Their Koszul sequence
shows that every section of \(G_i(l)\) is a sum of these determinants
times sections of \(G_i(l)\otimes J_i^{-1}\). In detail we need
\[
                H^j(G_i(l)\otimes J_i^{-j-1})=0,\qquad 1\le j\le p.
\]
On the three filtration quotients these follow by Kodaira vanishing,
since \(l>b_i+(p+1)C\). Expanding a determinant times a vector by
cofactors now writes the section as a sum of the original generating
sections of \(B_i\) with scalar coefficients in
\(H^0(T_i,(l-M)L)\).

These coefficients lift to \(Y\) by the two-equation Koszul sequence
and Kodaira vanishing, using \(l-M>1+2B_0\).
Every section on \(T_i\) thus has an ambient preimage mapping to zero
on all the other components. This proves hypothesis 2 of the velocity
lemma. Hypothesis 1 follows from the same three filtration quotients
and \(l-p>b_i\) by Kodaira vanishing and finite pushforward.
If \(n\ge l-p+2\), the lemma would lift all the components separately,
which we excluded. Therefore \(n\le l-p+1\), giving (1).

[Check 218](receipts/218_transverse_pairs.json) tests the contraction,
the cost of the exterior factors, the three sets of vanishing margins
and the point at which a nontransverse intersection can spoil the
separation.
