# An arbitrary line quotient and a bounded reduced surface

Use the setup of [the curve criterion](CURVE_ESCAPE.md). Thus \(F\) on the joined fourfold has class \(5+y_h|_{\mathcal X}-H^{-u}\). At the center write
\[
            0\to G\to F_0\to i_*Q_Y\to0,\qquad
                  Y\sim_{\rm num}qH,\quad q\ge1,
\]
with \(Q_Y\) a line bundle on the Cartier divisor. Write \(K_X=\kappa H\) numerically, where \(H=e\theta\), \(\kappa=12t/e<1\). Allow \(E=G(k)\), for a fixed positive \(k\), to fail generation on a surface. Impose the following conditions on its evaluation map.

* There is no divisor of failure.
* The two-dimensional part \(S\) of the locus of failure has bounded \(H\)-degree. At its generic points the ideal of maximal minors is reduced. No hypotheses are made at points of codimension at least three.

Use normalized degree \(\gamma(S)=\int H^2[S]/\int H^4\). Suppose in addition that
\[
                       104\gamma(S)<q(q-\kappa).                       \tag{1}
\]
Then a sequence of these data for \(u\to\infty\) at arbitrarily high orders suffices for **bounded rank-five representatives of the exact integral class**. In particular any bounded degree works for \(q\to\infty\). The converse existence construction uses the two columns in [the earlier test](SMALL_DIVISOR.md), with \(S\) empty. Condition (1) is a sufficient bound derived here. It is not necessary for the method, as the other tests below show.

Without (1) the proof still isolates a single remaining possibility. It requires fixed \(q\), an unbounded negative quotient with a bounded transverse class, and a **nonempty reduced union \(R_0\) of components of \(S\)** satisfying two specific intersection identities. These conditions also permit other exclusions. The argument allows arbitrary singular and nonreduced \(Y\).

## The third class with an error term

Use the notation of [the line calculation](ANY_LINE.md):
\[
 \begin{gathered}
 r=u-q,\quad R=r-k,\quad U=u-k,\quad m=R+5k,\quad
       W=c_1(Q_X)+rH,\qquad Q_X|_Y=Q_Y,\\
 0\to E^\vee\to \mathcal O_X^8\to D\to0,\qquad
 A=c_2(D),\quad B=c_3(D),\quad J=mHA-B .
 \end{gathered}
\]
Here eight general sections are used. The sheaf \(D\) is generated and torsion-free by depth and the rank assumption in codimension one. We do not assume reflexivity. Its character is still (3) of the line calculation. The classes \(A\) and \(m^2 H^2-A\) remain effective or zero by the two codimension-two rank conditions.

On the surface \(S\), evaluation has rank three at each generic point. Otherwise all maximal minors belong to the square of the maximal ideal in the regular local ring of dimension two. After clearing a three by three minor which is a unit there, the remaining entries generate the maximal ideal. Five general sections still have this property at all the generic points. In fact three generic columns supply the units. The residual values of two further columns generate the two-dimensional cotangent space there. These are simultaneous open conditions on constant combinations, since the original section system generates the space over the residue field. The corresponding condition for eight general columns follows too. The flag for \(J\) in [the curve proof](CURVE_ESCAPE.md) still has the required codimension. On a rank-three stratum the first three columns are dependent in codimension at least one in parameter space. Thus \(J\) is still effective or zero.

Let \(T\) be the scheme of failure of five general sections. The dual sequence has last term \(\mathcal I_T L\), where \(L=\det E\), as in [the five-section proof](FIVE_SECTIONS.md). In particular \(T\) is empty or a pure Cohen-Macaulay surface. It is generically reduced on \(S\) by the generic point calculation and is reduced at all other generic points by general evaluation on the generated open. For the latter assertion use the universal matrices on that open. The rank-three locus is smooth, and the lower ranks have codimension at least six, so generic smoothness and the dimension count apply. Hence \(T\) is reduced. Write \(T=S\cup T_1\) by separating off the components in \(S\).

Write \(t_Z=\operatorname{ch}_3(\mathcal O_Z)\) for any of these surfaces. The classes of interest satisfy
\[
                A=[T],\qquad B=-mH[T]-2t_T.
\]
Moreover
\[
    \mathcal U=\operatorname{coker}(\mathcal O^5\to E)
       =\mathcal E xt^2_X(\mathcal O_T,\mathcal O_X)L^{-1},
       \qquad
          \operatorname{ch}_3(\mathcal U)-t_T=B.                       \tag{2}
\]
These are the dual ideal sequence and Newton's identities. At each generic point of \(S\) every section of \(E\) vanishes in \(\mathcal U\) because the chosen columns already give the entire evaluation image there. One general extra section is nonzero in \(\mathcal U\) at all generic points of \(T_1\). The sheaf \(\mathcal U\) is pure of dimension two by the dual length-two resolution, and generically a line on \(T\). Thus this extra section gives an inclusion \(\mathcal O_{T_1}\to\mathcal U\) by testing the kernel at all generic points. The natural map from \(\mathcal E xt^2_X(\mathcal O_S,\mathcal O_X)L^{-1}\) is injective by dualizing the quotient to \(\mathcal O_S\). The kernel of that quotient is supported in codimension two, so its first sheaf Ext vanishes. Its image in \(\mathcal U\) has zero intersection with \(\mathcal O_{T_1}\) by purity. Together the two images exhaust the generic ranks. For reduced \(S\), its higher sheaf Ext beyond degree two is supported in dimension zero, by depth at codimension-three points. Consequently
\[
       \operatorname{ch}_3(\mathcal U)\ \ge\ t_{T_1}-t_S-mH[S],
              \qquad t_T\le t_S+t_{T_1}.
\]
Here inequalities mean that the difference is an effective curve class or zero. The last one uses the injection from the union into the direct sum. In conclusion
\[
                     B+mH[S]+2t_S\ \ge\ 0 .                            \tag{3}
\]

All reduced unions of components of \(S\) form a bounded family. For instance a reduced pure surface of degree at most \(d\) in projective space is set-theoretically cut out by forms of degree \(d\). For any external point project each irreducible component finitely to a hypersurface in three-space so the fiber through that point misses the component. This is possible by the dimension count on general centers and the general linear space through that point. The degree of the image is at most the component degree. Multiply the separating equations and pad to degree \(d\). Use the finite parameter spaces of linear systems of that degree. On each irreducible base take the reduction of the total zero set. Its generic fiber is geometrically reduced in characteristic zero, so after shrinking its fibers are reduced by [Stacks, Lemma 37.26.4](https://stacks.math.columbia.edu/tag/0578). Apply generic flatness and Noetherian induction. This gives the claimed boundedness including singular surfaces, so \(t_S\) has bounded norm.

## The exceptional eigenvalue is still impossible

We claim again
\[
                            q\|W\|=O(1+m).                             \tag{4}
\]
Suppose it fails. Repeat [the omitted-direction argument](CURVE_ESCAPE.md). The error on the left of its (2) was \(O(m/(qs^2))\), where \(s=-\langle H^3W\rangle\) on the divergent subsequence and brackets mean integration divided by \(H^4\). Equation (3) contributes only \(O((1+m)/(qs^2))\), uniformly over all projectors. Its scalar contribution before division is likewise \(O(1+m)\). Since \(qs/(1+m)\to\infty\) and \(m^2\ge qs-O(1+m)\), this makes no change to the argument. In particular \(s/m\to\infty\), the other fifteen eigenvalues are \(O(m)\), \(q\) is bounded and \(\langle HPA\rangle=O(m)\) for the exceptional projector \(P\).

The same [change of slope](MIXED_SLOPES.md) gives a saturated rank-one subsheaf \(I\) and a generated torsion-free quotient \(Q\) of rank three. Write
\[
        I=\mathcal I_{R_0}\mathcal L,\qquad
        d=c_1(Q),\quad c_1(\mathcal L)=mH-d,\qquad
        a=\langle H^3d\rangle,\quad \langle H^2 P d\rangle=O(1).
\]
Here and later the ideal can be the unit ideal. We spell out why **the defect is a reduced union of components of \(S\)**. The depth of \(I\) at codimension at least three is at least two by the resolution of \(D\), the depth lemma and torsion-freeness of \(Q\). Thus its defect scheme is pure of codimension two if nonempty. Moreover \(\mathcal L=I^{**}\) maps to \(D^{**}\), and its inverse image of \(D\) is exactly \(I\), since \(Q\) is torsion-free. The defect \(\mathcal L/I\) therefore embeds in \(D^{**}/D\). The latter vanishes in codimension two off \(S\). At the generic points of \(S\) the local presentation consists after cancellation of one column generating the maximal ideal by its entries. By row operations it reduces to \((x,y,0,0,0)^t\) for regular parameters \(x,y\). Thus \(D\) is the sum of a free module and the maximal ideal, and the defect has length one. This proves the assertion by purity.

Now use [the linear Euler estimate](GENERATED_EULER.md) on \(Q\), which requires no local presentation. It gives \(\|c_2(Q)\|+\|c_3(Q)\|=O(1+a)\) and \(\chi(Q)\le O(1+a)\). Also \(\|d^j\|=O(1+a)\). In the second class
\[
                A=[R_0]+(mH-d)d+c_2(Q)
\]
so \(ma=qs+O(1+m+a)\), \(a\sim qs/m\to\infty\), \(a=O(m)\). The classes \(c_2(I),c_3(I),c_4(I)\) have sizes \(O(1),O(m),O(m^2)\), by expanding \(e^{mH-d}(1-\operatorname{ch}(\mathcal O_{R_0}))\) and using boundedness of the surface. Thus
\[
          B=c_3(I)+[R_0]d+(mH-d)c_2(Q)+c_3(Q)=O(ma)=O(s).
\]
The final omitted means in the curve proof give \(x_i=U/2+o(m)\) for all the other eigenvalues. As there, \(\langle c_4(D)\rangle\sim-qm^2s/4\). The extra terms in passing from \(c_4(D)\) to \(c_4(Q)\) have size \(O(m^2+ma)\). Newton's formula and Riemann-Roch then give \(\chi(Q)/\int H^4\sim m^3a/24\), contradicting the linear upper bound. This proves (4).

## Keeping the ideal in the bounded-degree argument

For \(r\) bounded use [the arbitrary line proof](ANY_LINE.md) directly after (4). If \(r\to\infty\), apply ordinary polar slopes to \(D\) as there. We get again \(I=\mathcal I_{R_0}\mathcal L\), now with
\[
          c_1(\mathcal L)=RH+V,\qquad V\text{ in a finite set}.
\]
Its quotient \(Q\) and the kernel \(W_0\) of \(\mathcal O^8\to Q\) are bounded by the exterior product argument. The defect proof above is independent of the slope test, so \(R_0\) is again a reduced union of components of \(S\). We have
\[
              0\to G^\vee(-k)\to W_0\to I\to0 .                       \tag{5}
\]
We use subsequences to keep fixed all the classes from bounded families. In the second character the ideal adds only a bounded term, so \(qW=RV+O(1)\). In the third it adds \(O(R)\). Thus the two limits of (6) of the arbitrary line proof are unchanged. For \(q\to\infty\) they give \(V=0\) and \(W=0\) eventually. This gives the result by [the prescribed-line criterion](SMALL_DIVISOR.md). For bounded \(q\) fix it on a subsequence. The same limits give \(V=qH\) or \(V=0\).

If \(V=qH\) then \(W-rH\) is bounded. Dualizing the divisor sequence and twisting gives a quotient
\[
                   G^\vee(-k)\to T=i_*(Q_Y^{-1}(Y-kH))
\]
with kernel \(F_0^\vee(-k)\). Its target has a resolution by two bounded lines. The map extends across (5) since \(\operatorname{Ext}^1(I,T)=0\) for large \(R\). In fact by duality this is tested by the third Ext from \(T\) to \(I K_X\), zero by the two lines and uniform positive twist vanishing for the bounded normalized ideal. The kernel of the extended map is bounded, as it is the kernel of a surjection between bounded sheaves. Its class has character
\[
               (5+bZ)e^{-kH}-e^{UH}\operatorname{ch}(\mathcal O_{R_0}).
\]
Boundedness in degree three forces \(R_0\) empty. The kernel is now an extension of the line \(\mathcal L\) by \(F_0^\vee(-k)\). Recover the required bundle by [the rank-four lifting and correction](RANK_FOUR.md).

## The remaining identities

For \(V=0\) keep \(W\) fixed, since \(qW\) is bounded. In this case write
\[
 \begin{split}
  \operatorname{ch}(Q)&=8-(5+bZ)e^{-kH}+e^{RH}\Delta,\\
  \Delta&=\operatorname{ch}(\mathcal O_{R_0})
                             +(e^{qH}-1)(1-e^{-W}).
 \end{split}                                                          \tag{6}
\]
The first nonzero component of \(\Delta\) can occur in degree two. Boundedness in degrees three and four gives \(H\Delta_2=H\Delta_3=0\). Write \(\gamma=\gamma(R_0)\), \(w=\langle H^3W\rangle,\ v=\langle H^2 W^2\rangle\). Equivalently
\[
 \boxed{\quad H[R_0]=-qH^2 W,\qquad
          2\langle Ht_{R_0}\rangle=q(v-qw)=q(v+\gamma).\quad}           \tag{7}
\]
In particular \(\gamma=-qw\). If the surface is empty then \(W=0\) by hard Lefschetz. Again the prescribed-line criterion finishes the proof. If nonempty, \(w<0\).

For every reduced pure surface on \(X\) one has
\[
                      2\langle Ht_{R_0}\rangle\le\kappa\gamma .        \tag{8}
\]
Indeed on a resolution of each component, the canonical line has a nonzero section by pulling back a suitable invariant two-form from the torus. A general hyperplane curve on each resolution is smooth, and adjunction gives twice its genus minus two at least its degree, summed over components. It maps finitely and birationally to the corresponding reduced curve on the surface. General hyperplanes avoid the images of any contracted curves and the other exceptional images are met properly. A reduced curve has Euler characteristic at most that of its normalization, including intersections of distinct components. Thus the Euler characteristic of the full hyperplane curve is at most \(-\gamma\int H^4/2\). Riemann-Roch as in [the curve argument](CURVE_ESCAPE.md) gives (8).

In a unitary eigenframe of \(W\) let \(P_i\) be the rank-one projectors. Put \(p_i=\langle HP_i[R_0]\rangle/\gamma\). They are nonnegative, sum to one and are at most \(1/2\) since \((H-P_i)^2\) has nonnegative degree on the surface and \(P_i^2=0\). By the first identity in (7) the eigenvalues of \(W\) are \(w(16-240p_i)\). Consequently
\[
                v=w^2(16-240\textstyle\sum p_i^2)\ge-104w^2 .
\]
Equations (7) and (8) force \(q(q-\kappa)\le104\gamma\), contradicting (1). More generally \(v<0\) is necessary, so **any polar quotient class** also gives the claimed conclusion, with no size condition beyond bounded degree of \(S\). A polar quotient here includes arbitrary flat twists.

[Check 163](receipts/163_defect.json) tests the Chern corrections for an ideal, the error on a union of surfaces, the length-one local defect and the omitted-direction calculation. Its extremal value \(104\) is for the elementary projector inequalities alone. These tests do not imply that the equality list is realized by a surface with (7).
