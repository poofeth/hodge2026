# A four by four determinant controlled by one rank-17 bundle

There is a way to remove the [trivial-source singularity](SOURCE.md) and keep just one ambient bundle to test. The following is an existence and equivalence result. It does not establish smoothness of the remaining ambient deformation problem.

* Fix the same seven analytic branches as in [the tower construction](TOWER.md). At every finite order, one can use a bundle \(D\) on the joined abelian family of **rank 17, determinant trivial and central second character \(bZ\)**. The positive integer \(b\) is fixed once for all the orders. This does not require an increase in the number of branches.
* Choose one order, for instance through total degree thirteen. There is one fourfold and a transverse four by four determinant with the same primitive pairing and jet compatibility as before. The source is a sum of four distinct flat lines. The target is a quotient of a twist of \(D|_X\), with one further polar twist.
* For this determinant the relative equisingular deformation problem maps formally smoothly to that of \(D\) on the ambient polarized family. An equisingular deformation recovers a deformation of \(D\) up to isomorphism. Conversely one can lift the divisor along **any** lift of the recovered bundle over a small extension. Thus formal smoothness over the spin periods is equivalent in the two problems. So is existence of a formal section through the given center.

The rank-17 bundles at successive orders have not been identified with restrictions of one another. The proof gives no slope stability for \(D\). In fact the concrete rank-17 presentation below has a positive line summand. The rank is fixed even before restricting to \(X\).

## Constructing the ambient bundle

Use the integral class \(y_h\) on the ordinary scheme \(\mathcal B_{S_h}\) in [the compatible classes proof](TOWER.md). Use a relative very ample line \(H\) of class \(e\theta\), and write \((u)\) for tensor product with \(H^u\). First represent \(32+y_h\) by an actual rank-32 bundle. The construction in [the rank-eight proof](FIXED.md) works on the sixteenfold with seventeen sections for the empty base locus and sixteen in place of four for each leftover rank. In detail, a power of \(H\) has seventeen sections without common zero, by dimension on the central fiber and properness over the local ring. Its Koszul complex makes \((1-[H^a])^{17}=0\) in \(K_0\) for a sufficiently large \(a\). This expresses \(y_h\) as a difference of generated bundles of equal rank \(s\ge16\). Take the cokernel of \(s-16\) general columns in the first bundle and the kernel of \(s+16\) generating columns for the second bundle. Rank failure has expected codimension seventeen. Their sum has the stated class and trivial determinant.

Add 240 trivial lines. Call the resulting bundle \(G\), of rank 272. For \(n\) large, take the quotient \(R\) of \(G(n)\) by 256 everywhere independent sections. At the central fiber its rank is sixteen, and with \(\lambda=c_1(H)\),
\[
       c_1(R)=272n\lambda,\qquad
       \operatorname{ch}_2(R)=bZ+136n^2\lambda^2.
\]
Also \(\det R=H^{272n}\) on the whole base. Thus \(D_{16}=R(-17n)\) has zero first character and second character \(bZ-2176n^2\lambda^2\). This rank-sixteen option suffices if one wants only the primitive component. To keep the exact second character use
\[
        \boxed{\qquad D=R(-21n)\oplus H^{64n}.\qquad}                  \tag{1}
\]
The rank-sixteen part now has first character \(-64n\lambda\) and second character \(bZ-2048n^2\lambda^2\). The line cancels both polar terms exactly. The determinant is trivial with its actual line identification. The higher characters can depend on \(n\).

## Constructing the determinant

The remaining steps apply to any fixed ambient bundle of rank \(s\ge5\), trivial determinant and second character \(bZ\) at the center. Use \(s=17\) for (1), or use the rank-32 representative directly for a fixed entire central character. Once a particular bundle on a particular joined level is selected, make the following choices once.

Take \(X\) by twelve sufficiently high cuts of class \(t\theta\) as before, so restriction induces isomorphisms on \(H^i(\operatorname{End}D_0)\) for \(i=0,1,2\). On \(X\) let \(T\) be a sum of \(s-4\) distinct flat lines of product one. Let \(E\) be a sum of four distinct flat lines of product one. They can be restrictions from the dual abelian family, for example using torsion of order 65,537 with the distinct labels in [check 116](receipts/116_one_bundle.json). Choose \(a\) large after the cuts, and take
\[
           0\longrightarrow T\xrightarrow{u}D(a)|_X
                        \longrightarrow U\longrightarrow0 .
\]
The general map has rank \(s-4\) everywhere, by generation and dimension. Finally choose \(l\) large after this sequence and take a general matrix
\[
                       g:E\longrightarrow F=U(l).
\]
Use the sequences on the joined base, with the same maps on the center. The choices of general maps lift by high twist. The divisor line is \(L=H^{sa+4l}\). In particular we can use the determinant lifting and uniqueness calculation directly in size four.

The rank strata give ordinary nodes precisely at corank two and no higher corank. The node count has leading term \(20l^4\int_X\lambda^4\) by the formula \(c_2^2-c_1c_3\) of the virtual target minus source, positive for large \(l\). The defect at \(K_X L^2\) is one. Indeed twist the resolution in [the source calculation](SOURCE.md) by \(K_X L\). All positive cohomology of its terms except the leftmost vanishes by large \(l\), and \(H^4(K_X)\) there contributes the single relation. The projective kernel incidence \(p:Y\to X\) with hyperplane class \(\eta\) has
\[
       p_*\eta=c_2(F-E)
          =\left(\binom{s}{2}a^2+3sal+6l^2\right)\lambda^2-bZ .
\]
Here \(E,T\) have trivial rational Chern classes. The projective bundle formula gives the same result as in the trivial-source case, integrating \(\eta\,c_4(F\otimes\mathcal O(1))\) on \(\mathbb P(E)\) in the convention of lines. Thus the primitive pairing is
\[
                  -b\,t^{12}\,12!\,161280/5 .
\]
The maps to the full jet and the seven branches of the joined base give the compatible motions, including the same first-order normal sections on every overlap. Approximation on each analytic branch keeps the specified common jet.

## Recovering a single ambient deformation

For a small extension use fixed determinant lines \(\det E=\mathcal O\), \(\det F=L\). Normalize the section as in [the source proof](SOURCE.md). That argument recovers the marked presentation uniquely over every Artin base up to unique isomorphism, and compatibly under restriction. Untwist to recover \(U\).

The sequence with quotient \(U\) lifts uniquely up to unique isomorphism over any given lift of \(U\). To verify this, write \(B'=D(a)|_X\) for the middle term at the center. We arranged
\[
            \operatorname{Ext}^i(B',T)=0\qquad(0\le i\le2).
\]
These are negative twists, so duality on the fourfold gives the vanishings. For a fixed quotient lift, the local automorphisms of the sequence inducing the identity on the quotient have infinitesimal space \(\mathcal Hom(B',T)\). Indeed an infinitesimal change of the middle term has image in the kernel and determines its own restriction there. Local splittings always lift. Their triple overlap errors are a two-cocycle in this Hom sheaf tensored with the small kernel. Changing the overlap lifts removes the errors by the second vanishing. The first and zeroth cohomology vanishings then give uniqueness of the isomorphism class and of the isomorphism extending the smaller identification. This recovers \(B'\), hence \(D|_X\).

Finally the restriction of the ambient bundle deformation problem to the fourfold is an equivalence on the marked deformation groupoids. At each small step, injectivity of the map on \(H^2\) of endomorphisms detects vanishing of the ambient obstruction. The isomorphism on \(H^1\) adjusts and identifies the lifts, and the isomorphism on \(H^0\) lifts and identifies the changes of frame. The required restriction maps follow by resolving the cuts. Every negative term in that resolution has cohomology only in degree sixteen, hence enters from total degree four onwards. The obstruction cocycles restrict by pulling back transition functions, including when the cuts vary.

This recovers a deformation of the single central \(D\) from every equisingular lift. We allow its determinant to move in the formal neighborhood of the trivial line during recovery.

## Why the remaining choices lift freely

Suppose the divisor data have been recovered over a smaller base and a lift of \(D\) is given. Its first twist and restriction lift \(B'\). The flat lines in \(T\) stay separate along every Artin deformation. The cross first Ext groups vanish as in [the source argument](SOURCE.md). Each line lifts freely in the dual abelian family. Choose the last line to enforce \(\det T\simeq\det D|_X\) so that the quotient retains its prescribed determinant. This is possible even if the lifted \(D\) has changed determinant. Line identifications lift since the global units lift. Equivalently one could fix the determinant of \(D\) by twisting it by an infinitesimal inverse \(s\)-th root.

The map \(u\) lifts because \(H^1(\mathcal Hom(T,B'))=0\) by the first high twist. Lift its quotient. Likewise lift the four summands of \(E\), adjusting the last to keep product one. By the final high twist \(H^1(\mathcal Hom(E,F))=0\), so lift \(g\) and normalize the determinant by a unit. This gives the equisingular lift over the specified larger base. In particular the map to ambient deformations has the small-extension lifting property even with the preceding divisor fixed.

Starting from the central point, every Artin deformation of \(D\) is reached by this procedure. Consequently a failure of formal smoothness of either problem over the periods gives a failure of the other. In one direction first reach the smaller bundle deformation by a divisor, then use divisor smoothness and recover the lifted bundle. In the other direction use the free choices just proved. The same argument gives equivalence for a compatible full formal section, by applying it at every order. Formal sections can be approximated in the finite matrix or bundle charts as in [the jet construction](JETS.md).

[Check 116](receipts/116_one_bundle.json) verifies the two ambient ranks, the exact polar cancellation, the fourth-order degeneracy coefficient, the restriction degree range and the primitive coefficient after the two twists. It includes a wrong line degree, a wrong cross term and a repeated torsion label. The rank bound in (1) does not bound either generating twist or the central Hilbert polynomial of the determinant.
