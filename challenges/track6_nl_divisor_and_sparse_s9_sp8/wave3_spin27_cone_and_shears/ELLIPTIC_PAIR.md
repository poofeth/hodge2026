# A full polar degree is necessary in the middle

Use the setup and either lifting hypothesis of [the outside term test](END_TERMS.md). On a common multiplication cover take upper bounds on the exponents in the indicated coresolutions, in units of the pulled-back principal polarization. Allow extensions and direct summands as there. Suppose the bounds are
\[
 \begin{array}{c|ccc}
   &E,E^\vee&A,C^\vee&A^\vee,C\\ \hline
   \text{upper bound}&d&a&c .
 \end{array}
\]
For \(0\le d<1\), assume
\[
              a\le d,\qquad a+3d<2,\qquad a+c<1.                     \tag{1}
\]
Then **there is no such monad**. Thus in particular if the outside shifts are balanced at opposite polar powers of magnitude at least one with no error, the middle requires at least one full polar degree. The result extends to strict margins in (1). For example any fixed magnitude at least one works for shifted pushes with sufficiently small errors at fixed \(d<1\), under the same lifting hypothesis. All three ranks may be arbitrarily large.

The obstruction takes place on an ordinary product of two elliptic curves. Here is the surface fact used in the proof.

## A rank-two bundle on a product of elliptic curves

Let \(S=E_1\times E_2\), \(H\) the product principal polarization, \(p,q\) its projections. Suppose \(W\) is a rank-two bundle with determinant \(p^*L_1\otimes q^*L_2\) of degrees \((1,1)\). If \(W\) is stable on the general fibers of **both** projections, then
\[
                               \int_S c_2(W)\ne1.                     \tag{2}
\]
In fact we will only need to exclude the indicated integer.

On \(E_1\) a stable rank-two bundle \(F\) of determinant \(L_1\) is unique up to isomorphism. A section exists by Riemann-Roch, and has no zeros by stability. It gives a nonsplit extension of \(L_1\) by the trivial line. The extension group is one dimensional by duality. Choose \(F\) from a general fiber of \(q\). Since stable bundles are simple and the determinant on these fibers is fixed, \(M=q_*\mathcal Hom(p^*F,W)\) has rank one. It is torsion-free by flatness of the Hom bundle over the curve, hence a line bundle. The evaluation
\[
                           U=p^*F\otimes q^*M\longrightarrow W
\]
is generically an isomorphism by generic base change. In particular it is injective. On each fiber it is nonzero as a map of bundles, even when it drops rank. Indeed the map from the direct image modulo a local parameter to the sections on the fiber is injective by the direct image sequence for multiplication by that parameter.

Write \(l=\deg M\). The determinant vanishes on a sum of vertical fibers \(q^*D\) with \(\deg D=1-2l\). In particular \(l\le0\). We claim
\[
                         \int_S\operatorname{ch}_2(W)\le l .          \tag{3}
\]
The inverse matrix gives \(U\subset W\subset U(q^*D)\) by the adjugate formula. Over a fiber of multiplicity \(r>0\) filter \(W/U\) by pole order in the outer quotient. Each of the \(r\) layers injects into \(F\) up to a constant line. It has rank one on \(E_1\). Indeed at the generic point of the fiber the two elementary divisors of the evaluation have orders zero and \(r\), by the nonzero map on that fiber. Each layer is then a line of degree at most zero by stability. The second character of a layer pushed onto the surface has integral its degree, by the trivial normal bundle or Riemann-Roch. The contribution of \(U\) is \(l\), proving (3).

If the second Chern number is one, the left side of (3) is zero. This forces \(l=0\) and \(D\) a single point. For a general \(x\in E_1\) the restriction to \(\{x\}\times E_2\) is an upper change of \(M^{\oplus2}\) by one length at that point. It lies between \(M^{\oplus2}\) and \(M(D)^{\oplus2}\) and corresponds to a line in their quotient at that point. A constant change of basis puts this line in the first coordinate. The result is \(M(D)\oplus M\), unstable on that fiber. This proves (2).

## The exterior section is a plane in the middle bundle

Suppose the monad exists. By [the outside term bound](END_TERMS.md), \(d\ge1/2\) and the ambient section is of exterior degree two with \(m=1,n=0\). Replace the complex by its dual if necessary. Write \(L\) for the corresponding line of class \(\theta\), and \(U\) now for the open locus where the complex is a bundle \(G\). Its complement has codimension at least five. We have \(a+d<1,\ 2a<1\) by (1) and \(d\ge1/2\). In the complex computing \(\Lambda^2P\otimes L^{-1}\), the terms before degree zero thus have vanishing cohomology below degree 16, by the common cover calculation. Moreover the \(A\otimes C\) summand in degree zero has no sections since \(a+c<1\). The ambient class therefore has an ordinary representative
\[
                0\ne R\in H^0(B,\Lambda^2 E\otimes L^{-1}).
\]
Indeed the only contribution left in total degree zero on the first page is the displayed space and the first differential imposes the ordinary cycle equation. There are no incoming higher differentials or outgoing ones after it. That equation puts \(R\) in the exterior square of the kernel of \(\beta\) on \(U\), by contracting one index with \(\beta\).

The square of its image in \(\Lambda^2G\) vanishes on \(U\). It would be a section of \(G^\vee\otimes\det G\otimes L^{-2}\). The determinant comes from the determinant of the complex and is flat. Degree zero for \(P^\vee\) with this twist is zero by the bounds on \(E^\vee,C^\vee\), and restriction to \(U\) is an isomorphism in that degree by local cohomology. Thus \(R^2\) also vanishes in \(\Lambda^4(E/A)\) on \(U\).

In fact \(R^2=0\) already in \(\Lambda^4 E\). Use on \(U\) the exterior resolution of \(\Lambda^4(E/A)\). Its terms before \(\Lambda^4 E\) are
\[
            \operatorname{Sym}^j A\otimes\Lambda^{4-j}E,\qquad
                        j=1,2,3,4 .
\]
Exactness follows from local splitting and the homogeneous Koszul resolution. Twisted by \(L^{-2}\), their exponent bounds are \(ja+(4-j)d-2\le a+3d-2<0\). Each has zero cohomology in degree \(j-1\), first on \(B\) by the cover argument and then on \(U\) by codimension at least five. The map on sections from \(\Lambda^4 E\) is therefore injective, which proves the assertion. Since \(R\ne0\), it gives a rational plane in \(E\). This step is why the first inequality involving \(3d\) is included.

## Integrality forces the forbidden surface number

Restrict to a general translate of a product of two coordinate elliptic curves on \(B\), where the section is generically nonzero. Call this surface \(S\), with class \(H\) as above. Saturate the plane in \(E|_S\), obtaining \(W\). It is locally free. Indeed its quotient is torsion-free, so the kernel has depth two at the closed points of the smooth surface. The section \(R\) gives a nonzero map \(L|_S\to\det W\) by extension across finitely many points.

On each general coordinate fiber the maximal slope of \(W\) is at most \(d\). This follows by pulling to the multiplication cover and using the initial embedding of \(E\) in sums of lines, with exponents at most \(d\) in normalized units. The bound passes to extensions or direct summands and to subbundles. Thus the effective difference \(\det W-L|_S\) has degree at most \(2d-1<1\) on both fibers. Both degrees are integral, so both are zero. An effective divisor of zero \(H\)-degree is empty. Hence \(\det W=L|_S\), of the required product form. Also every line subsheaf on a general fiber has degree at most zero, proving both stabilities in (2).

Write \(c_2=\int_S c_2(W)\). We show that \(c_2=1\). Use a further multiplication cover \([u]\) of \(S\), divisible by the first cover degree parameter, and choose a rational \(v\) with \(d<v<1\), with \(vu^2\) integral. The bundle
\[
                     J=[u]^* W^\vee\otimes\mathcal O_S(vu^2H)
\]
is generated off finitely many points for sufficiently divisible \(u\). Indeed on the cover, after choosing a lift of the translating point, the dual of the coresolution of \(E\) becomes a resolution of the dual by sums of lines in the first sixteen positions. After twisting, all these lines are generated and have no higher cohomology, since \((v-d)u^2\) grows. Arbitrary flat factors do not affect this for high polar degree, by translations. The dual thus twisted is generated and has zero first cohomology, the latter by the resolution on the surface. Both facts pass to extensions and direct summands. The dual of \(W\) is a quotient of that of \(E|_S\) off the finite set where the saturated quotient fails to be locally free. This proves the generation assertion.

For such a rank-two bundle \(J\) on a smooth surface,
\[
                    0\le\int_S c_2(J)\le\int_S c_1(J)^2 .
\]
A general section has at most finitely many zeros by the incidence dimension count away from the exceptional set. Their length is the second Chern number. Wedge this section with two further sections. The two resulting determinant divisors can be taken to meet properly, since the linear system obtained by wedging with the first section has no fixed curve. Their intersection contains its zero scheme, giving the upper bound. If a determinant is a unit, the section has no zeros and the bound follows as well.

Divide by \(u^4\) and use \(H^2=2\). With \(\epsilon=v-1/2\) this reads
\[
       0\le c_2-2v+2v^2\le 2(2v-1)^2,\qquad
                \frac12-2\epsilon^2\le c_2\le\frac12+6\epsilon^2 .
\]
Since \(0<\epsilon<1/2\), we get \(0<c_2<2\), proving the required integer value. This contradicts (2). The argument uses no extension of the rational plane along the period family.

[Check 173](receipts/173_elliptic_pair.json) tests the cohomology margins, all surface interval cases on rational grids, both fiber types, and the pole filtration for elementary divisors through order 16. It includes a higher-rank leading coefficient fault and the failure of the interval at one. The proof excludes \(d<1\) under (1). It makes no assertion of existence at one.
