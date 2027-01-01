# Why the surface example cannot move in seven directions

There is a first-order obstruction to the [surface version of the divisor change](ZERO_SCHEME.md). In the Pfaffian equations a smooth connected zero surface with normal determinant of degree zero can lose **at most one** period direction. A nonzero class cut by a complex codimension-two subtorus of the Gaussian sixteenfold loses **at least four**. The latter bound is sharp over Gaussian planes. In particular the surface example at the end of that note cannot extend with its Pfaffian data over the joined family, even to first order in all seven variables.

## The one possible obstruction

Let \(S\) be a smooth connected surface which is the zero scheme of \(\nu\) in [the lifted equations](PFAFFIAN.md). Assume \(\deg_\theta\det N_{S/X}=0\), as required by [the class calculation](ZERO_SCHEME.md). Suppose the data lift over the full first-order period base, with \(\iota_\nu A=0\) also there. No flatness over the base is assumed for the new zero scheme. Work with the untwisted determinant choices of that note.

On \(S\), the bivector \(A\) has rank at most two by \(A\wedge A/2=s\nu\). Its zero set misses the ample divisor \((s=0)\). It is therefore finite, since every projective curve meets the divisor. On the complement \(S^\circ\) of this finite set, let \(W\subset V|_{S^\circ}\) be its rank-two image plane. Then \(\det W=L^{-3}\) there. Differentiating \(\iota_\nu A=0\) along the central fiber and using \(\nu|_S=0\) gives a bundle injection
\[
      d\nu:N_{S/X}\longrightarrow
                   F=(V/W)^\vee\otimes L,\qquad \operatorname{rk}F=3 .
\]
It is injective on fibers because \(S\) is the smooth scheme cut out by the entries of \(\nu\). The target has trivial determinant. Hence the quotient is the line \((\det N_{S/X})^{-1}\).

For a first-order motion, lift coordinate patches of \(S\) into the moving fourfold locally. Evaluate the moving section there and take its first-order coefficient. It lies in \(F\) on \(S^\circ\) by the same differentiated equation. Changing local lifts changes the coefficient by \(d\nu\) of a normal vector. Thus its residue gives a linear map
\[
      \mathbb C^7\ \longrightarrow\
      H^0\big(S^\circ,(\det N_{S/X})^{-1}\big)
                  = H^0\big(S,(\det N_{S/X})^{-1}\big).
\]
The equality follows by extension across the missing points on a smooth surface. This space has dimension at most one. A nonzero section would have no divisor by the degree and would trivialize the line.

Every direction in the kernel lifts the embedded surface. To see this also at the missing points, the residue in the larger bundle \((V^\vee\otimes L)|_S/d\nu(N_{S/X})\) is defined everywhere. Its vanishing on the open set implies its vanishing on all of \(S\). Locally choose two of the entries cutting out \(S\) with independent derivatives. Their lifts still cut out a flat first-order surface. All remaining entries restrict to zero on it, since their joint first-order value after the unique normal correction is zero. The lifted zero schemes agree on overlaps, giving the assertion.

Consequently the rank of the first variation of Hodge type of \([S]\) is at most one. Indeed a flat embedded lift gives a lift of the perfect complex \(\mathcal O_S\), locally given by the two equations. Apply [Buchweitz and Flenner, Theorem 4.4](https://arxiv.org/pdf/math/9907004#page=7) to its second character as in [the degree calculation](DEGREE.md). When the modification is given with bounded output and sufficiently large \(u\), the unique exterior lift supplies the required equations over the first-order base.

## The lower bound for every complex plane

Use the marking of [the trace computation](verify_01_trace.py), with holomorphic space \(S_8\otimes\mathbb C^2\) and real skew Clifford matrices \(g_j=\gamma_j\otimes I_2\). Write \(g(z)=\sum z_jg_j\), with \(g(z)^2=-(z\cdot z)I\), and \(\epsilon=I_8\otimes J\) with \(J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\). For any complex two-plane \(P\) take the product of its holomorphic area form and its conjugate. In the antiholomorphic coordinates of this marking the plane is
\[
                             P'=\epsilon\overline P .
\]
Its infinitesimal Hodge loss is the rank of
\[
      z\longmapsto \left(P\xrightarrow{\,g(z)\,}
                   \mathbb C^{16}\longrightarrow \mathbb C^{16}/P'\right).
                                                                         \tag{1}
\]
Indeed the two terms lowering the holomorphic wedge have independent remaining holomorphic basis vectors, and wedging with the antiholomorphic area form kills exactly \(P'\). Restricting such a class to \(X\) preserves the loss by weak Lefschetz in degree four and naturality under motions of the cuts. This applies to the class of a subtorus section meeting the cuts properly, or to any nonzero scalar multiple of that class.

For nonzero \(x\in P\) let \(I_x=\{a:g(a)x=0\}\), of dimension \(j\le3\) because it is totally isotropic in seven variables. The unprojected image at \(x\) has dimension \(7-j\). If \(j\le1\), projecting away two dimensions still gives rank at least four.

If \(j=2\), the image cannot contain \(\epsilon\overline x\). Otherwise \(g(z)x=\epsilon\overline x\) for some \(z\). Choose \(0\ne a\in I_x\) with \(a\cdot z=0\). Anticommutation gives \(g(a)\epsilon\overline x=0\), and commutation with \(\epsilon\) and conjugation give \(g(\overline a)x=0\). This contradicts \(a\cdot\overline a>0\) by the Clifford relation. Thus projection loses at most one of the five dimensions.

It remains to treat a plane for which \(j=3\) for **every** nonzero \(x\). The common kernel on \(S_8\) of a maximal isotropic three-space of Clifford operators has dimension one. For detail, choose paired isotropic bases with operators \(a_i,b_i\) scaled so that \(\{a_i,b_j\}=\delta_{ij}\) and all other anticommutators vanish. The three idempotents \(a_i b_i\) commute and have images \(\ker a_i\). The invertible maps \(a_i+b_i\) interchange the two eigenspaces of their own idempotent and preserve the others. All eight simultaneous eigenspaces have equal dimension, hence dimension one.

It follows that each \(x\) is a simple tensor. A two-dimensional linear space consisting of simple tensors has a fixed first or second factor. Otherwise the sum of two generators with both pairs of factors independent has tensor rank two.

* For a fixed color line \(\mathbb C v\), the image at a generator has color \(v\), while \(P'\) has color \(J\overline v\), orthogonal to it. Thus at least four dimensions survive.
* For a fixed spinor \(w\), the image in that factor is in the bilinear perpendicular to \(w\) by skew symmetry. The spinor factor of \(P'\) is \(\overline w\), outside that perpendicular. Again all four survive. For \(P=w\otimes\mathbb C^2\) with a three-dimensional annihilator they are the same four parameters for both colors, giving equality.

[Check 136](receipts/136_excess.json) uses exterior products and exact integer rank after realification. For example the span of \(e_0+i e_2,e_1+i e_3\) has loss four. All 56 tests of this form attained four. Omitting conjugation wrongly gives three in every one. Among the 120 coordinate planes the losses are six for 56 and seven for 64. The estimate above applies without any restriction to the enumerated planes. It makes no assertion about an arbitrary sum of these classes with a different geometric representative.
