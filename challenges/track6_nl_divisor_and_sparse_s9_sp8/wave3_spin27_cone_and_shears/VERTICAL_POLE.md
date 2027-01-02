# One fixed projection with a smooth normal parameter

Let \(Y\) be the fourfold or the sixteenfold over the length \(h\) jet on the generic period line. Let \(P\) be as in [the signed criterion](SIGNED_COST.md), supported on \(T\) of codimension at least two with central second character \(\alpha Z+\beta\theta^2,\ \alpha\ne0\). Use the class with support
\[
        \eta\in H^2_T(\Omega^2_{Y/R}),\qquad d\eta=0
\]
of [the local calculation](LOCAL_RESIDUE.md). Take a projection \(\pi\) to a plane of dimension \(p=d-2\) as there. In this result it can be a **single fixed projection**. Require it to be finite on \(T\) and smooth on \(Y\) near \(T\) except on a closed set of codimension at least four in \(Y\). All codimensions refer to the central variety. One can discard components of \(T\) of codimension at least three when using the degree-two local cohomology sheaf, which is unchanged by doing so.

Take an equation \(f\in H^0(Y,L^m)\), \(m>0\), nonzero on the center, and \(s\ge1\). Assume two conditions.

1. At the generic plane point, the one signed trace satisfies \(s_\pi(f^s g)=0\) for all affine polynomials \(g\), using a frame for \(L\).
2. Where the central equation vanishes on \(T\), its differential **along the projection fibers** is nonzero except on a closed set of codimension at least four in \(Y\).

Then
\[
                  \log h>C(1+sm)^d
            \quad\Longrightarrow\quad\text{the ordinary class criterion}. \tag{1}
\]
This version allows arbitrary parasitic mixed terms, including terms with large powers of the local parameters in their denominators. It does require a global equation. [The generic surface test](FIBER_RELATION.md) can use an equation with coefficients in a rational function field, but uses variations of the projection.

For a fixed smooth ambient divisor along \(T\) except in codimension at least four, the differential condition holds for a general linear projection. At one smooth point the general two-dimensional fiber tangent is in the kernel of a given nonzero differential in codimension two. Failure of smoothness of the ambient projection is a condition of codimension three on its differential. The embedding gives independent differentials at that point. The incidence dimension counts on \(T\) give the assertion. For example one may have isolated singularities of the divisor on the fourfold. This observation does not imply the trace identity for any of these projections.

## The pole complex

Use the complex
\[
                  B^j=\Omega^j((s+j-2)m),\qquad j\ge1 .
\]
In degree one the power of \(f\) is \(s-1\), and in degree two it is \(s\). In numerators the differential is \(f d-(s+j-2)df\wedge\). The map from regular forms starting in degree two multiplies by the corresponding powers of \(f\). The aim is to kill the image of the supported class in \(B\).

Off the exceptional set, by [the local calculation](LOCAL_RESIDUE.md) the trace hypothesis gives
\[
            f^s\eta_{\rm vert}=0\quad\text{in }H^2_T(\Omega^2_{Y/\pi}).
\]
The subscript means the image in forms relative to the projection over the period base. Indeed the generic affine polynomials test all local functions by finiteness of the support and passage to a sufficiently large finite quotient. Use coordinates etale over the reduced support at the generic point, available by separability. Vanishing at the generic support points suffices by depth at all higher codimensions. The same argument works on restriction to any open where the projection is smooth along the support.

Write \(M=\mathcal H^2_T(\mathcal O)\). We work with its global sections tensored locally with forms. They give the degree-two local cohomology groups by depth. We will find a unique plane one-form \(\nu\) in \(M\otimes B^1\) with
\[
                 f\,d\nu-(s-1)df\wedge\nu=f^s\eta .                   \tag{2}
\]
Here a plane one-form has only \(dy_i\) entries, for coordinates \(y_i\) on the plane. The mixed part of (2), with one plane and one fiber differential, is intrinsic since both vertical parts vanish. On \(\nu\) the operation taking that mixed part is linear over plane functions. This is important for descent.

## First calculation when the support lies in the divisor

Where all the supporting components lie in the central divisor there is an elementary formula. Use the local frame \(u=f\), a second fiber coordinate \(v\) and plane coordinates \(y_i\). Write \(\partial=\partial/\partial u\). Every local section of \(M\) in use is locally killed by a power of \(u\). Differentiation acts by the localization rule on fractions. It increases the highest nonzero pole order in \(u\) by exactly one. Indeed if \(u^a w=0,\ u^{a-1}w\ne0\), then
\[
                     u^a\partial w=-a u^{a-1}w,\qquad
                     u^{a+1}\partial w=0 .
\]
Here and below characteristic zero is used.

There is a plane one-form \(\tau\) with \(u^s(\eta-d\tau)=0\). Let \(\gamma\) be the \(dy_i\) part of \(\iota_\partial\eta\). If its order is \(a>s\), subtract the differential of \(-u\gamma/(a-1)\) from \(\eta\). The new \(dy_i\) part has order at most \(a-1\), by the identity just proved. The vertical part is unchanged. After finitely many steps the corrected form \(\eta'\) satisfies \(u^s\iota_\partial\eta'=0\), since the remaining coefficient comes from \(\eta_{\rm vert}\). By closedness
\[
                 u^{s+1}\mathcal L_\partial\eta'
                       =u^{s+1}d\iota_\partial\eta'=0 .
\]
The Lie derivative differentiates the coefficients in these coordinates. The order rule gives \(u^s\eta'=0\). Then \(\nu=u^{s-1}\tau\) works. It is unique even from the mixed equation since \(u\partial-(s-1)\) is injective on the \(u\)-power torsion by the order rule.

## Components meeting along a curve

Here is a proof that also handles components on which the central equation is not identically zero, even when they meet the others. Shrink the plane away from the images of the exceptional points or higher-dimensional exceptional set in \(T\), retaining finiteness there. Since \(T\) is finite over the plane, the discarded part of \(T\) still has codimension at least four in \(Y\). By excision use just a smooth neighborhood of the remaining support.

We describe two elementary facts about relative differentiation on \(M\). Locally on the plane, computation can be made after henselizing the plane base at a closed point and separating the finitely many support points. One may use a separably closed residue field. For clarity, restrict to an affine plane chart and choose frames and functions from the affine ambient chart. The support and all its finite thickenings are finite over the plane. After henselization each splits as the disjoint union of the factors at the separate points. Direct limits retain this decomposition for sections of the local cohomology sheaf, which are unions of their coherent subsheaves killed by successive powers of the ideal. Flat base change follows from a Cech localization calculation, and relative differentials commute with it. There are no higher direct images for the sections supported on the finite thickenings. Thus for the mixed part of (2), both existence and uniqueness can be tested in these factors by faithful flatness over the plane. Indeed these are the kernel and the class in the cokernel of a plane-linear map of quasi-coherent modules. One can test on closed points since the base is of finite type over the jet before henselization.

In a factor, choose fiber coordinates \(u,v\) giving an etale chart. They can be taken from affine functions near the point, with \(u=f\) in a frame when \(f\) vanishes there. Use monic polynomials \(A(u),B(v)\) over the henselian plane ring whose common vanishing contains the reduced support in that factor. Such polynomials exist by finiteness. Enlarge \(A\) by the factor \(u\) when \(u=f\). We can keep just the factors of these monic polynomials with the specified central roots, by Hensel's lemma. For the enlarged support, locally at this point the degree-two local cohomology module has the form
\[
       M'=M_u\otimes M_v,\qquad
       M_u=\mathcal O_{\rm base}[u,1/A]/\mathcal O_{\rm base}[u],
       \quad
       M_v=\mathcal O_{\rm base}[v,1/B]/\mathcal O_{\rm base}[v].
\]
Indeed for the coordinate plane use the two Cech localizations. In the etale chart the corresponding local factors agree at every thickness. The finite algebra cut out by \(A^k,B^k\) is henselian local at the chosen roots and the given etale point with identical residue field gives an isomorphism there on the local factor. The powers are cofinal with powers of \((A,B)\). The fraction identifications commute with the coordinate derivatives by the etale lifting rule, using a further thickness for a differentiated fraction. The original module injects in \(M'\), with image the sections vanishing away from the original support, by the localization sequence and depth two.

Each one-variable derivative is injective with flat cokernel. On bounded pole pieces take numerators of degree smaller than the degree of the denominator by monic division. These pieces are free over the base. The derivative into the next piece is injective on every residue field, since a rational function with polynomial derivative has no finite pole in characteristic zero. Thus it is locally split on these pieces, giving the assertion by direct limits. Consequently the two-variable complex for \(d_{\rm rel}\) on \(M'\) is exact in degrees zero and one. The same exactness holds on the original support. The unique primitive of a relatively closed one-form in the larger module vanishes away from the original support by injectivity there. For this last assertion one can also use the following local observation. A distribution with support finite over the plane that is killed by \(\partial_u\) at a stalk is zero there. Take a monic equation in \(u\) annihilating it, differentiate repeatedly and use the constant top derivative. This works on any open.

Where \(f\) is a unit, the vertical term is zero. By closedness the mixed coefficients are relatively closed one-forms, so have unique primitives. Together they provide \(\tau\) with \(\eta=d\tau\), since any remaining plane two-form has relatively constant coefficients and so is zero. This proves (2) there, with \(\nu=f^{s-1}\tau\).

At a point of \(f=0\) put \(u=f\) in the given frame. In \(M'\) write the mixed part of \(\eta\) as
\[
            \sum_i(a_i\,du+b_i\,dv)\wedge dy_i .
\]
Then \(\partial_u b_i-\partial_v a_i\) is killed by \(u^s\), since it is up to sign the \(y_i\) derivative of the vertical coefficient at fixed \(u,v\). In the cokernel \(Q_u=M_u/\partial_u M_u\), an element killed by \(u^s\) **before** passing to the cokernel has class a multiple of \([1/u]\). Indeed in the fraction module such an element has a representative with denominator \(u^s\), by multiplying by \(u^s\) before taking the quotient. All higher poles in this denominator have primitives. The same assertion holds with coefficients in \(M_v\), by flatness. Hence
\[
        \partial_v[a_i]\in \mathcal O_{\rm base}[1/u]_{\rm span}
                                      \otimes M_v\ \subset Q_u\otimes M_v ,
\]
where the subscript denotes only the span of the single residue class. Since \(\partial_v\) remains injective on tensoring by the quotient of \(Q_u\) by this span, \([a_i]\) itself belongs to the same submodule. Choose \(t_i\in M'\) such that \(a_i-\partial_u t_i\) is a multiple of \(1/u\) with coefficients in \(M_v\). Put \(\tau=\sum_i t_i\,dy_i\). The same Lie derivative identity as before gives
\[
               u^{s+1}\partial_u(\eta-d\tau)=0 .
\]
All coefficients of \(\eta-d\tau\) vanish off \(u=0\) by the monic equation observation. Therefore they are locally killed by powers of \(u\). Now the order rule gives \(u^s(\eta-d\tau)=0\).

The solution \(\nu=u^{s-1}\tau\) in the larger module is unique from the mixed part of (2). Indeed the kernel of \(u\partial_u-(s-1)\) vanishes away from \(u=0\) by dividing by \(u^{s-1}\) and using the monic equation observation. On \(u\)-power torsion use the order rule. This proves that \(\nu\) vanishes off the original support and so belongs to \(M\). Uniqueness and descent of the mixed solution now give the required global section in (2). The remaining horizontal identity can be checked after the same base change, since henselization is ind-etale and the lifted absolute coordinate derivatives over the period ring agree. Equivalently the residual plane form \(w\) satisfies \(f d_{\rm rel}w-s\,d_{\rm rel}f\wedge w=0\) by the pole differential, and the same injectivity argument gives \(w=0\).

## Extension and return

By (2) the degree-four supported class maps to zero in \(B\). Explicitly on the spectral sequence of local cohomology there are no rows below two. The class comes from forms starting in degree two. After eliminating its entry in form degree two it lies in form degrees at least three, where there are no entries of total degree four. This also explains why the primitive in form degree one is allowed.

The omitted codimension-four locus contributes no degree-four local hypercohomology to \(B\), by depth and starting degree one. Use localization with supports to conclude on all of \(Y\), and then forget supports. The [period argument](SUPPORTED_PERIODS.md) applies with the additional degree-one term in the primitive and the new exponents. The number of section coefficients is \(O((1+sm)^d)\), the equations have bounded scalar degree if one introduces the power \(f^{s-1}\) as described next, and the rational coniveau argument on the complement is unchanged.

To impose the high power use section variables for successive squares and successive products of the selected binary powers. At scale \(2^i\) there are at most two new sections of twist at most \(2^{i+1}m\), and the equations are quadratic in the sections. The sum of the numbers of variables and equations is \(O((1+sm)^d)\) by a geometric sum. Derivatives use the explicit scalar factors in the differential, with bounded polynomial degree. This proves (1).

## Why a curve needs attention

At a locus of codimension three a degree-three local cohomology class in the one-form term can intervene. There is no formal implication \(f\,dw=0\Rightarrow f^k w=0\) with fixed \(k\) even for a plane one-form supported there. Take local variables \(u,v,z,y\), projection \((z,y)\), base parameter \(x^h=0\), and \(f=uv-z-x\). In the local cohomology for \((u,v,z)\) put
\[
               w=\sum_{i=0}^{h-1}\frac{x^i\,dz}
                       {(i+1)u^{i+1}v^{i+1}z}.
\]
The two vertical derivatives are killed by \(f\) by telescoping, and \(dz\wedge dz=0\). Yet for \(0\le k<h\) the coefficient of \(x^k\,dz/(uvz)\) in \(f^k w\) is \((-1)^k/(k+1)\), by integrating \((t-1)^k\) on the unit interval. This warns against a depth argument through an omitted curve. It does not show that such a boundary occurs for the supported Chern classes in the question.

[Check 278](receipts/278_vertical_pole.json) tests the order correction, its ambiguity, the pole exponents and the local example.
