# Signed traces with one annihilating equation

Use a length \(h\) fourfold jet on the generic period line as in [the homotopy criterion](CARTIER_COST.md). Suppose \(P\) is a perfect complex supported on a closed set \(T\) of codimension at least two. Use the same central alternating second character \(\alpha Z+\beta\theta^2,\ \alpha\ne0\), with rational coefficients. The following implication allows **cancellation between the two parities**. It does not require a bounded rank, a bounded length of the complex or a bounded number of surfaces.

At the generic point of each supporting surface choose lifts \(y_1,y_2\) of a separating transcendence basis of its field \(k\), and lift two local parameters \(u,v\) cutting the surface on the center. Write \(R=k[x]/x^h\) for the coefficient ring in the completion \(R[[u,v]]\), using [the coefficient field construction](HALF_JET.md). Take these six choices of coefficient fields by changing the basis lifts to
\[
       y_i'=y_i+c_i u+d_i v,\qquad
        (c,d)=(0,0),(e_1,0),(e_2,0),(0,e_1),(0,e_2),(e_1,e_2).
\]
The \(e_i\) are coordinate vectors. In each chart let \(s(g)\) denote the alternating trace of multiplication by \(g\) on the completed perfect complex, now regarded as perfect over the corresponding \(R\). The output is in \(R\). See below for an explicit matrix formula.

Suppose a common global section \(f\) of \(L^m\) nonzero on the central variety satisfies
\[
        \boxed{\qquad s(fg)=0\quad\text{for all } g\in R[[u,v]]
                \quad\text{in each of the six charts at each surface}.\qquad}       \tag{1}
\]
Use any local frame for \(f\). Testing monomials \(g=u^i v^j\) suffices, and only finitely many can contribute for each complex. Then
\[
            \log h>C(1+m)^4\quad\Longrightarrow\quad
                          \text{the ordinary class criterion}.
\]
This uses just the one equation \(f\), without increasing its degree or decreasing \(h\). In dimension \(d=16\) use exponent \(16\), \(d-2\) basis elements and the \(\binom d2\) choices obtained by using all pairs \((e_i,e_j)\) for \(i<j\) in the last group. For existence with bounded degrees the converse follows from [the finite family of surfaces](SURFACE_NORMS.md) or the general maximal minors of an actual lifted bundle. A section of a fixed high polar power kills the given flat quotient, so (1) follows.

## The class with support

Write \(A\) for the relative de Rham complex starting in form degree two, and \(B_f\) for [the pole complex](ONE_POLE.md). There is a class with support
\[
        c(P)\in\mathbb H^4_T(A)\ \longhookrightarrow\
                                   H^2_T(\Omega^2)
\]
whose ordinary two-form projection is the alternating sum of half traces of Atiyah squares. Indeed take (2) of [the connection proof](CARTIER_COST.md) on the whole variety and (3) on the complement, choosing contracting homotopies on an affine cover of the complement. This is precisely a cocycle in the shifted cone of restriction. Compatible covers can be obtained by adjoining the open sets of the complement to the original cover. Choices do not matter. On common refinements interpolate the two connections and the two homotopies also in an interval variable, including the interval derivative as a simplex differential. The same identities and integration over that interval give a coboundary of the difference in the cone. Every term still has at least two variety differentials. This construction commutes with restriction and with projecting differentials to continuous relative differentials in a completion.

The injection holds because the sheaves of forms have local cohomology along \(T\) only in degrees at least two. This follows by depth on the smooth center and the base filtration. The same applies to \(B_f\), with \(\Omega^2(m)\) in place of \(\Omega^2\). Thus the map on the two degree-four groups with supports is detected by multiplying the two-form class by \(f\). Vanishing can be tested at the generic points of codimension two. Indeed local cohomology along the remaining closed sets of codimension at least three vanishes in degree two, and \(H^2_T(\Omega^2)\) consists of sections of the corresponding local cohomology sheaf by the same depth bound. Completion at the generic points is faithfully flat and commutes with the Cech localization test.

In the six charts project the two-form to the coefficient of \(du\wedge dv\) after setting the differentials of the chosen basis lifts equal to zero. The projections jointly detect the full two-form with local cohomology coefficients. In the original frame the rule is \(dy_i\mapsto-c_i du-d_i dv\), in addition to keeping the two parameter differentials. The first choice detects the pure normal coefficient, the next four isolate the four mixed ones, and the last isolates the coefficient of \(dy_1\wedge dy_2\). For larger \(d\) the pair choices isolate all the tangential pairs. These are projections of the same completed module, even though coefficient fields are used to calculate their values. The formulas for the \(dy_i\) follow by differentiation in the completed coordinates, using separability for the algebraic part.

## The local trace formula

Up to the common orientation of the support boundary, in each chart the projected class is
\[
                 \sum_{i,j\ge0}s(u^i v^j)
                     \frac{du\wedge dv}{u^{i+1}v^{j+1}}
              \quad\text{in } H^2_{(u,v)}(\Omega^2_{/R}).              \tag{2}
\]
Continuous forms are understood. The two-variable fractions here have unique coefficients since one takes the quotient of the joint localization by the two single localizations. Multiplication by \(f\) changes the coefficients to \(s(fu^i v^j)\). We prove (2) to account for arbitrary perfect complexes on the nonreduced base.

On this complete local ring the complex can be replaced by a quasi-isomorphic bounded complex of finite free modules. This does not change the local calculation. Such complexes split into contractible free pairs and a minimal complex by eliminating units, and a quasi-isomorphism of minimal ones is an isomorphism by reduction to the residue field. Contractible pairs give zero by using identity matrices and trivial connections. Isomorphisms and direct sums are respected by the connection calculation. This also shows independence under a chain of quasi-isomorphisms, or one can represent the resulting derived isomorphism by an actual map of the bounded free complexes.

Choose a trivial connection on the local complex with matrix \(D\). It has zero ordinary curvature and the primitive on the two opens \(u\ne0,v\ne0\) uses homotopies \(H_u,H_v\). Put \(a=dD\), differentiating in \(u,v\) only. The simplex degree one term of (3) in the connection proof is
\[
                  -\tfrac12\operatorname{str}(H_u a H_v a).            \tag{3}
\]
Indeed use \(K_t=((1-t)H_u+tH_v)a\), place \(dt\) first and integrate \(K_t\,dt\,\partial_t K_t/2\). The alternating traces of squares of the degree-preserving one-forms vanish. This gives the two-form component of the local boundary class, up to its cone sign.

## A free model with two normal coordinates

As in [the shorter-jet proof](HALF_JET.md), the object is perfect over \(R\). Write the actual completed complex over \(R\) as \(G\), with commuting operators \(U_0,V_0\) of multiplication by \(u,v\). Choose a contraction to a minimal bounded finite free \(R\)-complex \((F,\partial)\) with maps \(i,p,r\) satisfying
\[
             pi=1,\quad 1-ip=\partial_G r+r\partial_G,\quad
                           pr=ri=r^2=0 .
\]
One can do this even for the initially infinite free \(R\)-terms. They are free since flat modules over the Artin local ring are free, by lifting a basis modulo \(x\) and using flatness and nilpotence on the kernel. Choose lifts of bases of complements of cycles modulo \(x\), use the images of their lifts as partners, and split off the resulting free contractible pairs. In more detail, projection onto the image partners, followed by the inverse on the pairs, supplies the contracting operator \(r\). It has \(r\partial_G r=r,\ r^2=0\). The complementary chain projection \(1-\partial_G r-r\partial_G\) has differential zero modulo \(x\), and its terms are finite by perfection.

Put \(U=pU_0 i,\ V=pV_0 i\). They are nilpotent on \(F\). A power of each original operator kills all cohomology, so a further power vanishes in the derived category by truncation as at the end of [the homotopy proof](CARTIER_COST.md). Thus the corresponding power of the operator on \(F\) is nullhomotopic and zero modulo \(x\) by minimality. Nilpotence of \(x\) proves the assertion. In particular \(s(u^i v^j)=\operatorname{str}_F(U^i V^j)\), since the transferred operators compose in the homotopy category. The same truncation argument makes a power of the whole ideal act by zero, justifying the finite monomial test for power series.

The operators on \(F\) need not commute strictly. Use the following model with rows in exterior order \(1,e_1,e_2,e_1e_2\), and subtract exterior degree from internal cochain degree:
\[
 D=\begin{pmatrix}
    \partial & A & B & W\\
     0&-\partial&0&-B\\
     0&0&-\partial&A\\
     0&0&0&\partial
   \end{pmatrix},\quad
 A=u-U,\quad B=v-V,\qquad
 W=p(V_0 r U_0-U_0 r V_0)i .
\]
Indeed \(\partial W+W\partial=AB-BA\), so \(D^2=0\).

For exactness of this model over the polynomial ring \(R[u,v]\), begin with the Koszul resolution of the diagonal on \(G\) as in the shorter-jet proof. Its matrix is the one just displayed with \(G,U_0,V_0\) and zero \(W\). Write \(N\) for its part decreasing exterior degree, \(\tilde r\) for \(r\) with sign \((-1)^{\text{exterior degree}}\), and extend \(p,i\) on all four components. The corrected lift
\[
                    J=i-\tilde r N i+\tilde r N\tilde r N i
\]
is a chain map from the small model to the large one. Expanding uses \(N^2=0\), anticommutation with the signed internal differential and the contraction identity. The new terms in the small differential are \(pNi-pN\tilde r N i\), giving exactly the displayed \(W\) since the scalar cross terms contain \(pr\) or \(ri\). The map on each exterior graded part is \(i\), a quasi-isomorphism. Base change to the completion now gives the desired model, since all cohomology of the original complex has finite length there.

On the first open use the preliminary homotopy \(H_0=e_1\wedge A^{-1}\), combining left exterior multiplication and the indicated inverse. If the terms involving \(B,W\) are denoted by \(N'\), take \(H_u=H_0-H_0 N'H_0\). This is a homotopy since \(H_0\) contracts the remaining differential and all terms using \(N'\) twice with only \(H_0\) between vanish by the second exterior degree. Use the symmetric formula with \(e_2,B^{-1}\) on the other open. For the trace in (3) only \(H_0\) on each side contributes. In fact \(a=du\,\iota_1+dv\,\iota_2\) decreases exterior degree by one, and the corrections in the homotopies have exterior degree at most zero. Here \(H_0 N'H_0\) from the \(B\) terms vanishes by repeated exterior multiplication by \(e_1\), and the one from \(W\) has exterior degree zero.

The exterior alternating traces of \(e_1\wedge\iota_1 e_2\wedge\iota_2\) and \(e_1\wedge\iota_2 e_2\wedge\iota_1\) are \(1,-1\) respectively. Hence (3) gives, up to sign,
\[
                    \operatorname{str}_F(A^{-1}B^{-1})\,du\wedge dv.
\]
Expand the two finite inverse series to obtain (2).

## Consequence

Under (1) the image of \(c(P)\) with supports in the pole complex is zero. Forget supports to apply [the period argument](SUPPORTED_PERIODS.md). The argument is additive, so (1) can be imposed on the sum of the signed functionals of several complexes. Even if the individual homotopy exponents diverge, the sum can still have a common annihilator of small degree.

[Check 274](receipts/274_local_residue.json) verifies the transfer with a noncommuting pair, both homotopies, the trace formula, the change of projection, and planted losses of a projection and of the correction \(W\).
