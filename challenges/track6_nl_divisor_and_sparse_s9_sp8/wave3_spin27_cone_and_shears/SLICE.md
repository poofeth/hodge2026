# A six-parameter determinant and a reverse product on the fourfold

Write \(B\) for the sixteenfold and \(X\) for a smooth intersection of twelve members of \(|t\theta|\), with \(\theta=-iL\) the product principal polarization. Write \(h=h_Q\). Let \(R_0\) be the stable bundle from [the regular rotation](ROTATION.md), of rank \(r\) in integral slope units \(u\). Enlarge the unit beforehand as needed to have \(u h\) integral. One may take a stable factor after a multiplication cover, with its new rank, by [the return argument](RETURN.md). We use
\[
 \operatorname{ch}_1(R_0)=\operatorname{ch}_3(R_0)=0,\qquad
 \operatorname{ch}_2(R_0)/r=u^2(wZ-dh^2/2),\qquad
 w=11/116,\quad d=7/29 .
\]

## An actual nodal divisor

Take an integer \(k\) sufficiently large, lines \(M_\pm\) of classes \(\pm ku h\), and
\[
       V_0=R_0^{\oplus 58k^2}\oplus M_+^{\oplus 7r}\oplus M_-^{\oplus 7r}.
\]
Write \(R=(58k^2+14)r\) and \(c=11rk^2u^2/2\). Its first and third characters vanish and its second is \(cZ\). Take \(t\) sufficiently large after \(k\), and \(a\) sufficiently large after \(t\). For a general map \(\mathcal O_X^R\to V=V_0(a\theta)|_X\) take the determinant divisor. It has just nodes, and a single relation in the evaluation of \(K_X(\det V)^2\) there. The kernel incidence small resolution has a line of class \(H\) from the projective factor. With the notation
\[
              P_0=5\Xi-3L^2,\qquad Z=(P_0-8\theta^2)/5
\]
the pushforward and its pairing are
\[
    p_*H=\binom R2 a^2\theta^2-cZ,\qquad
    \int H\,p^*P_0=-\frac c5\,t^{12}12!\,161280 .
\]
In particular the additional column of [the nodal criterion](../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md) gains one rank. The number of nodes is
\[
 t^{12}16!\left(\frac{R^2(R^2-1)a^4}{12}+\frac85\,Rc a^2+\frac{176}{65}c^2\right).
\]
This uses \(c_2^2-c_1c_3\) with mixed coefficient \(-Rc a^2\) on \(\theta^2 Z\). [Verifier 80](verify_80_slice.py) checks the Newton identities and intersection coefficients. The sample numbers in [the receipt](receipts/80_slice.json) evaluate the formulas only. The order of choosing the three sufficiently large integers is part of the existence proof.

Here are details about deformation and the size choices.

* Serre vanishing and global generation give transversality of the rank strata, ampleness of \(V\), and the vanishings on the map bundle used in [the determinant lifting argument](../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md). The incidence is a smooth zero locus of an ample bundle, so its second cohomology has just one extra generator, as in that proof. Alternatively the determinant resolution twisted by \(K_X\det V\) computes the defect directly. The leftmost term is \(K_X\). All the other terms have vanishing higher cohomology for large \(a\), giving defect one and the full-support local duality relation.
* On the six-dimensional slice the classes \(h,\theta\) persist, and \(R_0\) lifts simultaneously. The cuts and the matrix lift by vanishing of the corresponding first cohomology. This gives simultaneous unramified formal deformations. For analytic motions one may use approximation on the relative Quot and section spaces as in the return argument. The primitive pairing is constant by the displayed pushforward. The conclusion concerns the chosen six directions.
* For the converse, the cross \(\operatorname{Ext}^1\)'s between the two line types and the \(R_0\) part vanish. To see this on \(B\), the line \(h\) has eight positive and eight negative eigenvalues. For any fixed vector bundle \(T\), cohomology of \(T\otimes M_\pm\) vanishes outside degree eight for sufficiently large \(k\). Resolve \(T\) to length 16 by sums of fixed negative polar lines, leaving a coherent last kernel. Such a resolution is obtained by successive global generation. The line terms after tensoring have index eight for large \(k\), so all groups above degree eight vanish by the long exact sequences. Use duality for the groups below eight. Use the argument also for \(2k\). The Koszul sequence for the cuts preserves these vanishings in degree one since for large \(t\) the negatively twisted terms have cohomology only in degree 16. Restriction also preserves the scalar two-form tests by weak Lefschetz.
* Any arc retaining a nonzero defect near the central divisor has to keep every node. Indeed any proper subset imposes independent conditions by the full-support relation, and this persists by openness. The matrix lifting argument then lifts \(V\) on \(X\) at every order. The cross vanishings lift its block projectors by changing frames at each order. The determinant of the positive line block forces \(h|_X\) to remain Hodge. By weak Lefschetz this forces \(h\) to remain Hodge on \(B\). In the linear period graph the equation is exactly the missing coordinate zero, since \(N_Qh\ne0\) and the other six lowerings kill \(h\). This gives the exact local period dimension **six**, also allowing ramification.

## Removing the high twist hypothesis from one test

Let \(g:E\to V\) be any transverse equal-rank determinant on \(X\), with both determinants polar and \(L_g=\det(V)\det(E)^{-1}\) ample. Fix a first-order lifting of \(X\) in the polarized family. Write \(o_E,o_V\) for the Atiyah obstructions. They have trace zero. If the determinant lifts equisingularly, then
\[
         ug=o_E+\lambda 1_E,\qquad gu=o_V+\lambda 1_V                 \tag{1}
\]
for some \(u\in\operatorname{Ext}^2(V,E)\) and \(\lambda\in H^2(\mathcal O_X)\). In this paragraph \(u\) denotes a map, independent of the slope unit above. The trace-free parts in (1) come from the kernel of \(H^2(S)\to H^2(\operatorname{im}m)\) in Section 2 of the determinant lifting proof. It is the image of \(H^2(\mathcal Hom(V,E))\) by the resolution, since \(H^3(L_g^{-1})=0\). Equality of the scalar parts follows by cyclicity. A simultaneous sign on the two obstruction classes is absorbed in \(u\). This argument requires no vanishing on either map bundle. Only the first-order implication is used.

When \(o_E=0\), composition gives an identity in the **whole** endomorphism cohomology of \(V\):
\[
                            o_V^2+\lambda o_V=0 .                    \tag{2}
\]
Apply this to the missing period direction and set \(G=N_Q h\), a nonzero multiple of the full symplectic form. We absorb the common slope unit in \(G\). Its square is nonzero on \(X\) by weak Lefschetz. A block of \(V\), ignoring polar twists, of normalized first character \(\mu h\) and second character \(w'Z+\alpha h^2/2\) gives
\[
                          \alpha G^2+\mu G\lambda=0 ,
\]
by the once and twice applied trace formula. Here and below, characters and \(G\) use corresponding units. For restrictions of bundles from \(B\) the obstructions restrict by naturality for any lifting of the cuts. Several tests follow.

1. The \(R_0\) block gives \(\mu=0,\ \alpha=-7/29\), which contradicts (2). Thus using a smaller twist with \(H^2(V^\vee)\ne0\) cannot supply the missing tangent of this direct sum when \(E\) lifts.
2. In the ordinary direct sum version of [the common inverse](COMMON.md), take the whole blocks corresponding to columns 0 and 19. The two rows \((\mu,\alpha)\) have determinant \(-0.07198988960341443\ldots\) at the Gaussian limit, computed by the determinant derivatives in [80](receipts/80_slice.json). The rank persists for all sufficiently close finite systems. Thus one \(\lambda\) cannot work for those two blocks either. This test uses the split presentation. It does not assume a splitting of [the coupled system](ADJOINT.md).
3. One can arrange that every designated block has \(\alpha=0\), by using \(R_0^{\otimes 203}\) with the two opposite twists \(\pm 7h\). Here \(203d=49\). For identical tensor factors (2) still fails. Trace against the transposition of two factors in the positive block. On a cycle of length two the two insertions see a squared multiplicity of four instead of two. Explicitly \(\operatorname{tr}((12)(A\otimes B))=\operatorname{tr}(AB)\), and the unswapped factors have ordinary trace. Dividing by the trace of the permutation gives the row \((7,-2d)\) in addition to \((7,0)\). This also tests why forgetting endomorphisms during an attempted repair matters.

## A difference with both sides nontrivial

The high input of [the adjoint construction](ADJOINT.md) can be used before taking adjoints. Take either of the two centered stable returns, writing \(w_i\) for the positive coefficient and \(d_i=(3-a_i)w_i\) for the defect in common units. The low and high cases have \(a_l<a_h<3\). Give them positive integer total ranks \(n_l,n_h\), multiples of their own ranks, satisfying \(n_ld_l=n_hd_h\). Pad by trivial factors to equal rank. The difference high minus low has second character
\[
                n_l d_l\left(\frac1{3-a_h}-\frac1{3-a_l}\right)Z .
\]
The first character is zero. This gives another actual detector on \(X\) by taking \(E\) the low side and \(V\) the high side with a sufficiently large polar twist. Indeed for the kernel incidence in \(\mathbb P(E)\) the same pushforward of the tautological class is \(c_2(V-E)\), by the projective bundle formula. Its primitive component is the negative of the displayed positive coefficient times \(P_0/5\). The twist can make the map bundle globally generated and remove both obstruction ambiguities in the determinant resolution. Both sides then have to lift, which fails already by the second character on either one. Without the high twist, (1) remains necessary but (2) need not hold.

The [next construction](KERNEL_SLICE.md) removes the square obstruction (2) and uses a presentation with nonvanishing reverse group.
