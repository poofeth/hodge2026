# All reduced surfaces have a canonical degree bound

Take a very general smooth intersection \(X\) of twelve members of \(|t\Theta|\) in the marked Gaussian product \(B\), with \(t\ge6\). Put \(h=c_1(\Theta)\). For every integral surface \(S\subset X\) and every resolution \(f:\widetilde S\to S\),
\[
                K_{\widetilde S} f^*h \ \ge\ 12t\int_S h^2.           \tag{1}
\]
Equality requires \(S\) to be the intersection of \(X\) with a fiber of a homomorphism from \(B\) to an abelian surface. These intersections are integral normal local complete intersections and have equality. No normality or local complete intersection hypothesis is made on \(S\).

For any reduced pure surface \(R\subset X\), in the notation of [the bounded surface proof](SURFACE_DEFECT.md), this gives
\[
                  2\int_X h\,\operatorname{ch}_3(\mathcal O_R)
                             \ \le\ 0 .                              \tag{2}
\]
Equality requires that all its components are such quotient fibers and that distinct components meet in at most finitely many points. In particular a zero scheme with nonempty reduced pure surface part and only additional defects at finitely many points is impossible in [the lifted Pfaffian test](PFAFFIAN.md) when \(\nu\ne0\) has no divisorial zeros and the two even bundle characters agree as in [the zero-scheme identity](ZERO_SCHEME.md), with equality of the full characters there. The proof is below.

## A vanishing for a generated bundle on a surface

On a smooth projective surface let \(H\) be nef and big. Suppose \(E\) is a globally generated bundle, \(D=c_1(E)\). For an integral positive twist \(lH\) one has
\[
              DH<lH^2\quad\Longrightarrow\quad H^1(E(-lH))=0.         \tag{3}
\]
Here \(H\) may be taken integral as in the application. Choose as many general sections as the rank. Their square matrix has full rank away from an empty or smooth determinant curve \(C\). Indeed the evaluations are onto at each point. In the universal matrix family the rank drop by two has codimension four and is missed, and the drop by one has a smooth stratum. Generic smoothness gives the claim on the surface. If everywhere invertible there is nothing left to prove, since \(H^1(\mathcal O(-lH))=0\) by duality and [Kawamata and Viehweg vanishing, Theorem 15.7](https://www.iag.uni-hannover.de/fileadmin/iag/homepages/schreieder/BirationalGeometry/Birational-Geometry.pdf#page=74).

Otherwise the cokernel is a line \(T\) on \(C\), by elimination of a unit minor. Its twist \(T(-C)\) injects into the trivial source restricted to \(C\), by the first Tor sequence for restriction. Let \(C_i\) be a connected component. Then
\[
        \deg T|_{C_i}\le C C_i=C_i^2
               \le (HC_i)^2/H^2\le (HD/H^2) HC_i .
\]
The middle inequality is Hodge index. Moreover \(HC_i>0\), since \(HC_i=0\) would force \(C_i^2<0\) while \(D\) is nef and \(D C_i=C_i^2\). Thus the twisted cokernel has no sections. The exact sequence and the same vanishing on the source prove (3). Equality cannot be allowed in (3). Take a generated ample line of class \(H\) on an abelian surface, \(E\) that line, and \(l=1\). Then \(H^1(E(-H))=H^1(\mathcal O)\) has dimension two.

## Splitting at small normal degree

Use a resolution of the graph of the limiting tangent planes of \(S\) as in [the resolution argument](RESOLVED_SURFACES.md). Put \(H=f^*h\). The bundle \(W\) of limiting tangent planes and the quotients \(Q=f^*T_X/W,\ Q_B=f^*T_B/W\) fit into
\[
           0\to Q\to Q_B\to\mathcal O(tH)^{12}\to0.                    \tag{4}
\]
Here \(Q\) has rank two. From the [variation of all twelve equations](RESOLVED_SURFACES.md), including translations, \(Q\) is a quotient of the pullback of
\[
  K=\ker\!\left(\mathcal O_X^{16}\oplus
      (H^0(B,\Theta^t)\otimes\mathcal O_X)^{12}
            \xrightarrow{(v,g)\mapsto (df_i(v)+g_i)}
                   (\Theta^t|_X)^{12}\right).
\]
In detail one spreads the smooth source, map and limiting planes over the parameter space of equations and takes simultaneous tangent lifts at the very general tuple. Their values modulo \(W\) are well defined since the differential of the source lands in \(W\). The translation directions already cover \(Q_B\). The kernel of the projection in (4) is thus covered by \(K\), also at the exceptional points. The [elliptic evaluation calculation](INSIDE_DIVISOR.md) gives global generation of \(K(3h)\). Consequently \(E=Q(3H)\) is generated on this resolution.

If \(c_1(Q)H<(t-3)H^2\), we have \(c_1(E)H<(t+3)H^2\). Equation (3) gives \(H^1(Q(-tH))=0\), so (4) splits. The quotient \(Q_B\) of a trivial bundle is generated, and its summand \(Q\) is generated as well. Hence \(c_1(Q)H\ge0\). In the other case the same inequality is strict already. This argument gives generation of \(Q\) throughout the stated open interval, a stronger conclusion than the bound on the determinant.

The determinant of the differential \(T_{\widetilde S}\to W\) has an effective zero divisor \(J\), and \(K_X=12t h\). Therefore
\[
                  K_{\widetilde S}=12tH+c_1(Q)+J.
\]
This proves (1). The intersection with \(H\) is unchanged by further blowups at points, so the statement is independent of resolution. At equality \(Q\) is generated with determinant perpendicular to \(H\), hence trivial. For example its quotient map to a Grassmannian is constant since its generated determinant has zero degree on a general pullback hyperplane curve. Equivalently use nefness and Hodge index to get numerical triviality and then two general sections with nowhere vanishing determinant.

By the splitting, \(Q_B\) has a trivial quotient of rank two. The two independent constant forms on \(B\) it supplies annihilate the tangent planes of \(S\). The [fiber proof](FIBER_SURFACES.md) now applies. The abelian subvariety generated by differences of points of \(S\) has codimension at least two, and two independent Gaussian rows give a quotient with a fiber containing \(S\). The incidence count for three points excludes positive-dimensional rank failure in every such fiber at the very general tuple. Its intersection with \(X\) is a normal connected local complete intersection surface, hence integral. Thus \(S\) is the entire intersection. Conversely for these surfaces adjunction on the smooth part gives (1) with equality, since the singularities and the images of exceptional curves are finite.

## The third character and the Pfaffian consequence

Take a general curve section of \(R\) by a sufficiently large \(d h\). It is reduced and its normalization is the disjoint union of the smooth sections on resolutions of the components. Indeed choose resolutions isomorphic over the smooth parts, avoiding contracted curves with the hyperplane, and use Bertini and finiteness on the resulting curves. By adjunction and (1) the sum of their Euler characteristics is at most
\[
                       -\tfrac12 d(12t+d)\int_R h^2 .
\]
The Euler characteristic of the reduced curve is no larger, by the injection into the normalization with finite cokernel. Riemann-Roch on \(X\) applied to \(\mathcal O_R(1-e^{-dh})\) adds \(d\int_X h\,\operatorname{ch}_3(\mathcal O_R)\) to this displayed bound as the exact formula for the Euler characteristic. This proves (2), including the equality statements. In particular, intersections along a curve would be detected in the cokernel on a general slice.

Suppose now the zero scheme of the nonzero Pfaffian vector has a reduced pure surface \(R\) away from finitely many points, with no other positive-dimensional support. The identity (1) of [the zero-scheme proof](ZERO_SCHEME.md) forces equality in (2). Indeed away from finitely many points the surface is Cohen-Macaulay since it is reduced and pure of dimension two. The degree-three character of its second sheaf Ext against \(\mathcal O_X\) is minus its third character by duality there. The two degree-two characters agree. Point corrections have no effect on either comparison. As usual the even-character assumption means the initial and final bundle characters have zero odd components and agree in the even components.

Take any component. It is a normal complete intersection locally, with trivial normal determinant, and disjoint from the others off finitely many points. On this open set the [first-order excess calculation](EXCESS.md) gives a residue in the inverse normal determinant, with only a further finite set lost where the alternating matrix is zero. A regular section there extends to the component by normality. The kernel of the linear residue thus has codimension at most one in the seven period directions. Each direction of that kernel lifts this **individual component** to first order. To check this at a removed point, lift the two local defining equations of the component arbitrarily in the moving fourfold. Off the point the required correction is a unique section of the normal bundle relative to these choices, because vanishing of the residue makes the normal derivative equation soluble with injective derivative. It extends over the missing point by normality and local freeness. The corrected equations still form a regular sequence giving a flat first-order lift. The local lifts agree, since they agree off the omitted points and differences are sections of the normal bundle. This uses no separation of the other components on the infinitesimal base.

But each such quotient fiber loses at least four directions by [the plane test](EXCESS.md), contrary to this conclusion. Positive-dimensional embedded defects or a thickening at the generic point of a component require other arguments.

[Check 182](receipts/182_reduced_surfaces.json) verifies the determinant bounds, the Riemann-Roch sign and a boundary failure of (3). Its numerical tests supplement the geometric argument.
