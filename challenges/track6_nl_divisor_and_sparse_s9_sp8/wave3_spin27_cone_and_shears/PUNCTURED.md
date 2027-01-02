# Lifting a bounded quotient away from finitely many points

This removes the Cohen-Macaulay hypothesis from [the divisor argument](INSIDE_DIVISOR.md). It uses the full jets inside the joined bases. It does not assume that the moving modification itself exists.

Let \(X_s\) be the smooth projective fourfold family on a period arc modulo \(z^s\), with \(X=X_1\), and let \(H\) be the relative very ample line. Consider a sequence of central exact sequences
\[
              0\to F_1\to W\to M(U)\to0,\qquad U\to+\infty,           \tag{1}
\]
where \(F_1\) is a bundle supplied with a bundle lift to \(X_h\), with \(h\to\infty\). Here \(F_1\) denotes the entire left term, including the dual and twist in (2) of the divisor argument. Suppose \(W,M\) range over bounded families of coherent sheaves of local projective dimension at most two, at most one away from finite sets. Let \(Z\) be the union of the supports of their second sheaf Ext against the structure sheaf with its reduced structure. Write \(j\) for deletion of \(Z\) at every level. At those points \(W,M\) have depth at least two.

**For each fixed \(l\), all sufficiently late sequences (1) lift on the complement of \(Z\) to level \(l\), with the specified \(F_l\), and all terms flat there.** The required size of \(U\) can depend on \(l\). This assertion gives no bound as \(l\) grows.

## Extending the sheaves back across the points

The lengths of the second sheaf Ext and hence the sizes of \(Z\) are bounded. Indeed stratify the finite type parameter spaces for \(W,M\) and take presentations by sums of fixed negative lines using uniform generation. The second syzygies are bounded bundles. The complexes computing the sheaf Ext from these resolutions have bounded cohomology, by flattening their successive images and cokernels. The same bounds hold when using the union of the two sets. By [local duality, Stacks, Section 47.18](https://stacks.math.columbia.edu/tag/0A81), the lengths of \(R^1j_*j^*W,R^1j_*j^*M\) are bounded by a constant \(d\). Their stalks are the second local cohomology, dual to the indicated second Ext after completion. Also \(j_*j^*W=W\) and likewise for \(M\) by depth. The corresponding first higher image vanishes for a bundle on \(X\), and on \(X_s\) by successive extensions.

Assume the lift has been made through stage \(s\) on the open set. Push it forward to \(X_s\) to get
\[
                    0\to F_s\to B_s\to C_s(U)\to0 .                   \tag{2}
\]
We remove the twist before pushing forward the last term. These are coherent sheaves. For example let \(M_a\) denote the untwisted right term on the open set reduced to stage \(a\), so \(C_a=j_*M_a\). In the open exact sequence \(0\to M_1\to M_a\to M_{a-1}\to0\), the inclusion is by \(z^{a-1}\) on local lifts, using flatness. The middle pushforward is coherent by induction since the other two are. Also \(R^1j_*M_a\) has length at most \(ad\). The same proof applies on the middle term in (1).

With \(c=C_s/z C_s\), the map \(c\to M\) has cokernel of length at most \((s-1)d\) and kernel of length at most \(d\). Indeed use \(0\to M_{s-1}\to M_s\to M_1\to0\) on the open for the cokernel. The kernel is \(C_{s-1}\) modulo the image of \(C_s\to C_{s-1}\), using the factorization of multiplication by \(z\), so the preceding sequence with kernel \(M_1\) gives the bound. At \(s=1\) both errors are zero. Thus \(c\) is bounded for fixed \(s\) by bounded quotients of finite length followed by extensions by sheaves of bounded length. Such extensions have finite type parameter spaces by stratifying resolutions and taking relative Ext on the strata. There is no flatness assertion at \(Z\) for (2).

## The obstruction to one more stage

Write \(i:X_s\to X_{s+1}\) and \(r:X\to X_s\). For a sheaf \(D\) on \(X_s\) put
\[
  K_D=\tau_{\ge-1} Li^*i_*D,\qquad \bar D=D/zD,\qquad
          r_*\bar D[1]\longrightarrow K_D\longrightarrow D
                                     \longrightarrow r_*\bar D[2].   \tag{3}
\]
The triangle follows by taking first Tor with the ideal \((z^s)\), which is the central structure sheaf. In this argument write \(W\) also for its central pushforward. Maps \(K_D\to W[1]\) are extensions of \(i_*D\) by \(W\) over \(X_{s+1}\), by derived adjunction and truncation. Restriction to the left of (3) is the map on reductions given by multiplying lifts by \(z^s\). This description follows directly from the Tor boundary and works for a nonflat \(D\).

We require a map \(K_{B_s}\to W[1]\) with two specified restrictions. On \(K_{F_s}\) use the given extension \(F_{s+1}\) pushed out along \(F_1\to W\). On \(r_*\bar B_s[1]\) use the natural map to \(W[1]\) by reduction on the open followed by pushforward. They agree on \(F_1[1]\). Therefore they give a map from the homotopy pushout
\[
                L=K_{F_s}\coprod_{F_1[1]} r_*\bar B_s[1]
                                  \ \longrightarrow\ W[1] .
\]
Concretely take the cone of the difference of the two inclusions into the direct sum, then apply the exact Hom sequence. By (3) the natural map \(L\to K_{B_s}\) has cone \(C_s(U)\). Indeed its map on the first objects \(r_*\bar B_s[1]\) is the identity, and on the third objects it is the inclusion \(F_s\to B_s\). The obstruction to extension therefore belongs to
\[
                           \operatorname{Ext}^2_{X_s}(C_s(U),W).      \tag{4}
\]
This is the same extension principle as [the triangle argument](MULTIPLE.md), retaining the failure of flatness over the omitted points.

Every class in (4) restricts to zero on the open for large \(U\), uniformly at this fixed \(s\). By adjunction use \(Lr^*C_s\) on \(X\). Its negative cohomology is supported at \(Z\), by flatness off \(Z\). Maps from this negative truncation to \(W[2]\) vanish, since they use only ordinary first and zeroth Ext from finite length sheaves to \(W\), zero by depth. Terms below degree minus two cannot contribute by truncation. Thus every class comes from
\(\operatorname{Ext}^2_X(c(U),W)\).
Choose a fixed \(p\) such that \(\mathcal I_Z^p\) kills \(\mathcal E xt^2_X(W,\mathcal O_X)\), possible by the length bound. Precomposing with \(\mathcal I_Z^p c(U)\to c(U)\) kills this entire group. In fact by Serre duality and uniform Serre vanishing the dual map is on global sections of the map
\[
   \mathcal E xt^2_X(W,\mathcal I_Z^p c)\ \longrightarrow\
                     \mathcal E xt^2_X(W,c)
\]
twisted by \(K_X(U)\). The families are bounded since \(s,p\) are fixed and \(Z\) has bounded size. One can use the same resolutions and stratification as above, now also for the image defining \(\mathcal I_Z^p c\). This sheaf map is zero because second Ext is the top of the resolution and is \(\mathcal E xt^2_X(W,\mathcal O_X)\) tensored with the input. The inclusion used for precomposition is an isomorphism off \(Z\). This proves the assertion about restriction.

Consequently on the open the prescribed extensions do fit together. The middle extension is flat since multiplication by \(z^s\) identifies its reduction with the new kernel, and the old quotient is flat over the shorter ring. Equivalently apply the local flatness criterion across the square-zero ideal. Agreement on \(K_{F_s}\) gives a map extending \(F_s\to B_s\), by equivalence of the two extensions of \(F_s\) by \(W\). It is injective with flat quotient by the exactness on the central fiber and flatness of both terms. Untwist the last term. Induction proves the assertion.

## Taking one threefold section

Use (1) for (2) of [the divisor argument](INSIDE_DIVISOR.md) in the remaining case \(V=0\) of [the bounded surface test](SURFACE_DEFECT.md). Here \(R_0\) is reduced pure, so its local rings have positive depth in positive dimension. Its ideal has projective dimension at most two on the smooth fourfold, at most one off finite sets. The extensions defining \(W,M\) give the asserted bounds, including boundedness by the same parameter argument. No Cohen-Macaulay assumption on the whole surface is needed.

Take the arc chosen in [the divisor argument](INSIDE_DIVISOR.md) and a single very general smooth \(T\in|H|\) avoiding all the finite exceptional sets in a countable subsequence. Choose it to cut every irreducible surface and irreducible divisor in the list integrally, with distinct components remaining distinct, and to retain the needed noncontainments. Bertini and countable avoidance allow this. It can also meet the open conditions in [the blowup calculation](BLOWUP.md). Lift the section on the arc by vanishing of first cohomology since \(e>12t\). Restriction of the lifted sheaves is flat over every indicated jet by regularity of the section on the center, using also the central sequences in (2) of the divisor argument. These are bounded central sheaves on \(T\). By [strong Artin approximation on the finite Quot charts](FILTERED_LEVELS.md) for this one arc, at sufficiently large fixed \(l\) such a jet gives a flat sheaf over the entire discrete valuation ring with **the same central sheaf \(M|_T\)**. The proof there uses generation and vanishing for the bounded family. It works for sheaves as well as bundles when one uses the entire Quot scheme. The asserted lift therefore holds for each sufficiently late member of the subsequence. No higher-dimensional central subscheme needs to be chosen in the approximation.

For integral \(Y\) the argument of [what can disappear from the surface](INSIDE_DIVISOR.md) now applies on the threefold. Its divisor \(Y\cap T\) is integral, the reduced surface parts become reduced curves and (3) there implies zero degree of the second character on \(T\). In the case of nonzero total torsion the closed torsion has generic rank one on \(Y\cap T\), so the central zero scheme of the ideal in the double dual is exactly \(R_0\cap T\). The flat closure of the generic zero scheme has a union of its curves as cycle and agrees away from \(Y\cap T\). In the other case the generic zero scheme has dimension at most zero and all the curves lie on the divisor. These assertions use only integrality of the divisor, including the rank-one subsheaf test.

For an integral divisor, let \(R_1\) be the union corresponding to those surviving curves and \(R_2\) the remaining components. The surviving curve class on the threefold comes from a flat sheaf and remains Hodge to first order. Cup product by \(H\) on \(T\) identifies \(H^2\) with \(H^4\). The divisor class obtained by inverting this map is polar by weak Lefschetz from \(X\), compatibility over the arc and the choice of its direction. Pushing to \(X\) gives
\[
       H[R_1]=\gamma_1H^3,\qquad R_2\subset Y,\qquad
                  \gamma_i=\frac{\int_X H^2[R_i]}{\int_XH^4}.         \tag{5}
\]
This proves the needed partition for arbitrary integral \(Y\). Here it is important to retain the actual center in the arc argument, so that a curve of a general section corresponds to the entire original component.

[Check 183](receipts/183_punctured.json) tests the reduction errors, top Ext and restriction to the complement in finite local models. The geometric argument gives the uniform assertion at each fixed order.
