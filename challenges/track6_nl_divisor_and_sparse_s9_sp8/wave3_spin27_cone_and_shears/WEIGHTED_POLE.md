# A single projection for singular equations

The [fixed projection test](VERTICAL_POLE.md) also works at certain singularities of the equation. Here is a local criterion and a shorter proof by extending across one codimension at a time. It avoids any need for the projection on the surface to be unramified along curves.

Use the same \(Y,T,\pi,\eta,f,m,s\). Require the ambient projection smooth along \(T\) through codimension three in \(Y\), finite on \(T\), and retain the single identity \(s_\pi(f^s g)=0\) for all \(g\). Replace condition 2 there by the following.

* At each point of \(T\) of codimension two or three in \(Y\) where \(f\) vanishes centrally, either \(f\) is a fiber parameter, or the following weighted condition holds in the completed local ring. In fiber coordinates \(u,v\) vanishing at the point, up to a unit \(f\) is weighted homogeneous of positive degree \(q\), for positive integer weights \(a,b\) on \(u,v\). The coefficients may depend on the plane and on the period parameter. Use this condition at the **whole jet order**. At codimension three it suffices instead to have a vertical vector field \(E\) such that \(E f=\lambda f\), with \(\lambda\) reducing to \(q>0\) at the point, and reducing at \(x=0\) to \(a u\partial_u+b v\partial_v\) in suitable formal fiber coordinates. Here \(x\) is the period parameter.

The same implication \(\log h>C(1+sm)^d\) suffices. For instance the trace equation can use a product of two independently lifted equations meeting transversely in the fiber coordinates along a curve. One need not know how to divide the trace into two parts each annihilated by a single factor. More generally several distinct linear factors in \(u,v\) can meet along a whole component, with coefficients depending on the plane.

## Local cohomology at the generic points

As in the [original calculation](VERTICAL_POLE.md), discard higher codimension components when taking the degree-two local cohomology sheaf. The vertical two-form of \(\eta\) is killed by \(f^s\). Use \(t=s+1\), and let \(B_t\) denote the complex there with \(t\) in place of \(s\). We seek, in the degree-two local cohomology sheaf, a plane one-form \(\nu\) such that
\[
                  D_{t-1}\nu=f^t\eta,\qquad
                  D_k=f d-k df\wedge .                                \tag{1}
\]
We first solve at every generic point of \(T\). The local cohomology module there is unchanged by completion, since its elements are individually killed by powers of the maximal ideal. More explicitly take direct limits of the Koszul fractions for powers of local parameters. At each finite thickness these quotients agree with their completions. The continuous coordinate derivatives give the original rule by taking one extra thickness when differentiating.

The plane function field has a finite separable residue extension at this point, with the basis lifts furnished by the projection. The completed ring is \(K[x]/x^h[[u,v]]\), meaning a two-variable series ring over the indicated coefficient ring. Degree-two local cohomology has basis \(u^{-i}v^{-j}\) for \(i,j\ge1\) over that ring of coefficients, with finite sums. If \(f\) is a fiber parameter, the elementary elimination in the fixed projection proof works. Where \(f\) is a unit, closedness and vanishing of the vertical coefficient imply that each mixed coefficient is a relatively closed one-form. Such a form has a primitive, by the weighted identity below with \(a=b=1\). After subtracting the differential of the resulting plane one-form the remaining plane two-form is relatively constant, hence zero.

In the weighted case use a frame making \(f\) homogeneous. With \(y_i\) plane coordinates, write the mixed part as \(\sum m_i\wedge dy_i\), with \(m_i\) relative one-forms. Then
\[
              f^t d_{\rm rel}m_i=0 .
\]
Indeed \(d_{\rm rel}m_i\) is up to sign the plane derivative of the vertical term. Differentiation of its annihilation can cost one power of \(f\). Put \(E=a u\partial_u+b v\partial_v\). Relative one-forms with coefficients in the fraction module have strictly negative weights under \(\mathcal L_E\). A term \(u^{-i}v^{-j}du\) has weight \(-ai-bj+a\le-b\), and similarly for \(dv\). Treat each weight \(l\) separately. The relation on \(d_{\rm rel}m_i\) holds weight by weight since multiplication by \(f^t\) is homogeneous. Cartan's identity gives
\[
                f^t\big(m_{i,l}-d_{\rm rel}(\iota_E m_{i,l}/l)\big)=0.
\]
Hence with \(\tau=\sum_{i,l}(\iota_E m_{i,l}/l)\,dy_i\) the mixed equation in (1) holds for \(\nu=f^{t-1}\tau\). The difference in (1) is a plane two-form \(w\), satisfying \(D_t w=0\) since \(D_tD_{t-1}=0\). It follows that
\[
                   (E-(t+1)q)(fw)=0 .
\]
All coefficient weights are negative, so \(fw=0\). This last step can lose **one** power. Replace \(t\) by \(t+1\) and \(\nu\) by \(f\nu\) uniformly, using \(D_t(f\nu)=f D_{t-1}\nu\). This proves the full equation at the generic points.

## Extension at codimension three

Use \(r=s+2\) for the exponent just reached. The solutions at the finitely many generic points give a plane one-form on an open neighborhood of them in the support satisfying (1) with \(r\) in place of \(t\). Indeed these are stalk sections of the local cohomology sheaves. Shrink to make all equations hold and discard pairwise intersections at this stage. Let \(C\subset T\) be the omitted closed set of codimension at least three in \(Y\). Its localization sequence gives a single obstruction
\[
             w=\partial\nu\in H^3_C(B_r^1),\qquad D_{r-1}w=0
\]
to extending the primitive as a degree-two local cohomology class. It is a plane one-form near the codimension-three points, since the plane subbundle of one-forms is defined there. The last identity holds because \(f^r\eta\) already extends. These are maps of sheaves over the period base, so localization is natural also for the differential. By depth it suffices to check \(fw=0\) at the generic points of \(C\) of codimension three.

There the image in the plane has codimension one by finiteness. After a finite separable residue extension the completed local ring uses one plane parameter \(z\) and two vertical parameters, with the period coefficient ring as above. This follows by smoothness of the projection, choosing lifts along the image of a separating transcendence basis and then etale coordinates. The local cohomology coefficients have finite expansions in \(u^{-i}v^{-j}z^{-k}\), \(i,j,k\ge1\).

* Where \(f\) is a unit the vertical derivatives of \(w/f^{r-1}\) vanish, giving zero by the fraction expansion. If \(f=u\) is a vertical parameter, the equation gives \((u\partial_u-(r-1))w=0\), also forcing zero.
* In the weighted case contract the mixed equation with \(E\). For each plane coefficient one gets \(f E w=(r-1)\lambda f w\), so \((E-r\lambda)(fw)=0\). This last operator is injective. Reduce by successive powers of \(x\) first. On each resulting fraction module the eigenvalues of \(E\) on monomials are \(-ai-bj\). The nonconstant terms of \(\lambda-q\) lower total pole order. Thus on the highest nonzero order all diagonal entries \(-ai-bj-rq\) are strictly negative. This proves the assertion including the vector field variant.

Consequently \(f\nu\) extends to a section of the degree-two local cohomology sheaf with coefficients in \(B_{r+1}^1\). Its differential is \(f^{r+1}\eta\) by injectivity of restriction in degree two away from codimension three. The spectral sequence and the [period argument](SUPPORTED_PERIODS.md) now give the conclusion, with pole exponent at degree two at most \(s+3\le4s\). If there are no weighted singular points, both increases after the generic calculation can be omitted and one may use \(s\) throughout by the elementary elimination.

A family \(uv-q(z,x)\) with \(q\) not identically zero does not in general satisfy the weighted condition. The [local failure](VERTICAL_POLE.md) uses precisely this missing hypothesis. [Check 280](receipts/280_weighted_pole.json) tests the weights, homotopy on negative fractions, the two increases in exponent and a smoothing term.
