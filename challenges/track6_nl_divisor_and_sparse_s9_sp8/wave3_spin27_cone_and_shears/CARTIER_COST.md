# Local homotopies with one divisor equation

On the fourfold period jets, consider **any** bounded complexes of bundles \(E^\bullet\). The ranks, twists and lengths of the complexes can all vary. Assume their central alternating second characters are
\[
                   \alpha Z|_X+\beta\theta^2|_X,\qquad
                     \alpha,\beta\in\mathbb Q,\quad \alpha\ne0 .
\]
Use the generic algebraic line and ample \(L\) of [the period test](SUPPORTED_PERIODS.md), with jet length \(h\). Suppose there is a section \(f\) of \(L^m\), nonzero on the central variety, such that **locally in codimensions zero through two** multiplication by \(f\) on the complex is homotopic to zero. The homotopies can be different on different opens. Require them over the jet. For example this holds for a two-term resolution of a sheaf killed by \(f\), including a matrix factorization of \(f\) of any size. Then
\[
               \log h>C(1+m)^4
                  \quad\Longrightarrow\quad
                        \text{the ordinary class criterion}.          \tag{1}
\]
The constant is uniform in these data. The same argument on the sixteenfold has exponent 16. The converse for existence with bounded \(m\) follows from the [whole tower return](WHOLE_TOWER.md). Indeed take one actual bundle over the full period ring, map a sum of equal negative lines of the same rank to it by general lifted sections and use the determinant and adjugate. The cone has the required central second class with a polar correction.

In particular this gives a test for [the complexes on fixed surfaces](FIXED_SUPPORT.md). It can be used with unbounded generic lengths in both parities and without any bound on their number. There is no assertion that one can bound \(m\) in that construction.

## A connection proof with explicit poles

Let \(D\) be the differential matrix of the complex. Work first on the open where the local homotopies are available, using a finite affine cover. To obtain this open from the pointwise hypothesis, use that a matrix equation \(DH+HD=fI\) in a stalk holds on some neighborhood. The complement has codimension at least three.

For each cover member choose a local connection preserving degrees, for instance the trivial one in each frame. On the intersection of \(l+1\) members interpolate the connections affinely with barycentric coordinates \(t_i\) on the algebraic \(l\)-simplex, adding the exterior derivative in the simplex directions. Write \(\nabla\) for this connection and \(R=\nabla^2\). All forms on the variety are relative to the jet. Use ordinary matrix multiplication with exterior multiplication of forms. Use the alternating trace \(\operatorname{str}\) over the complex degrees. With degree-preserving endomorphisms it has the usual trace identities, including signs from moving forms. An odd complex endomorphism moved past another odd one contributes a further minus in the alternating trace.

Integrate the compatible family
\[
                         -\tfrac12\operatorname{str}(R^2)              \tag{2}
\]
over the simplices with simplex differentials first. Integration means ordinary rational polynomial integration, valid over the jet ring. Stokes gives the total differential \(\delta+(-1)^l d\) after integration, with \(\delta\) the alternating Cech differential. The forms are closed by the connection identity \(\nabla R=0\). They have at least two variety differentials since \(R\) has at most one simplex differential. This gives a cocycle in the complex starting in form degree two. It also works on the entire variety using the same construction without homotopies.

Its two-form term is the alternating sum of half traces of Atiyah squares. To see the sign, write the three connection matrices in one frame as \(A_0,A_1,A_2\). The terms of \(R\) involving simplex differentials are \(dt_j\wedge(A_j-A_0)\) for \(j=1,2\). The oriented integral of \(dt_1dt_2\) is \(1/2\). Thus (2) gives
\(\operatorname{str}((A_1-A_0)(A_2-A_1))/2\), the transition formula of [the determinant proof](FRAME_POLE.md). Changing the cover or local connections gives the same class by interpolation, integrating also along the extra unit interval. Equivalently extend the original cover by opens covering the omitted locus and use its restriction to the original subcover.

Off \(f=0\) divide each chosen homotopy by the section and interpolate, obtaining \(H\) with
\[
                 DH+HD=I,\qquad a=[\nabla,D],\qquad K=H a .
\]
Here \(a\) is a regular one-form in the variety directions, \(aD+Da=0\), and \(K\) preserves complex degrees and has at most a simple pole. With our matrix convention \([K,D]=-a\). Consequently \(\nabla'=\nabla+K\) commutes with \(D\), and so does its curvature \(R'\). This implies
\[
                \operatorname{str}((R')^2)
                    =\operatorname{str}\big((DH+HD)(R')^2\big)=0.
\]
No square-zero condition on the local homotopies was used.

Put \(\nabla_u=\nabla+uK\) with curvature \(R_u\), taking \(u\) as a scalar. The derivative of \(\operatorname{str}(R_u^2)/2\) in \(u\) is \(d\operatorname{str}(K R_u)\) by the curvature identity. Thus (2) is the exterior differential of
\[
      \int_0^1\operatorname{str}(K R_u)\,du
             =\operatorname{str}\left(KR+\tfrac12 K\nabla K
                                               +\tfrac13 K^3\right). \tag{3}
\]
Here \(\nabla K\) uses the induced connection on endomorphism-valued forms. Each term has at least two variety differentials. The part in two such differentials has pole at most two, since the simplex derivative does not differentiate \(f\). The three-form part has pole at most three. Integrating yields a primitive in the [pole complex](ONE_POLE.md) with equation **\(f^2\)**, whose allowed pole orders relative to \(f\) in degrees two through four are \(2,4,6\). This bound has no rank or amplitude factor. The identities hold in this complex since \(f\) is a nonzerodivisor on the jet by the filtration over the period ring and the assumption on the center.

In degrees starting at two the pole complex has locally free terms. Its local hypercohomology along the omitted set vanishes in degrees below five by depth at least three, using the jet filtration if necessary. Thus vanishing in degree four on that open implies vanishing on the whole variety. The ordinary cocycle (2) and this pole vanishing now meet the hypotheses of [the period test](SUPPORTED_PERIODS.md), with degree \(2m\). Absorb the factor in the constant. This proves (1).

## When annihilation suffices

In the matrix factorization case \(D G=fI,\ G D=fI\) is precisely the required local homotopy. More generally a single sheaf killed by the equation has zero multiplication on its resolution in the derived category, hence a nullhomotopy locally by bounded projectivity. This extends to a complex with at most \(l\) nonempty cohomology degrees at each point of interest if one uses \(f^l\) in place of \(f\). Induct on the truncation triangles. If multiplication on the upper quotient vanishes, the map factors through the lower term, so multiplication by its annihilator kills the composite. This is an exponent in the derived category. One must distinguish it from the power killing just the individual cohomology sheaves.

[Check 271](receipts/271_cartier_cost.json) tests the connection changes, alternating trace, simplex signs and pole orders, including nonsquare-zero homotopies and a wrong order of multiplication.
