# Reduced surfaces in smooth modification divisors

Take a very general central fourfold given by twelve cuts of class \(t\theta,\ t\ge4\). Let \(H=e\theta,\ e>12t\). In [the bounded surface criterion](SURFACE_DEFECT.md), replace the degree inequality (1) by the following conditions.

* The polar modification divisor \(Y\) is smooth.
* Each union of components of the bounded reduced surface \(S\) is Cohen-Macaulay. For instance \(S\) can be normal or a disjoint union of surfaces locally cut out by two equations.

Then the conclusion still holds for **every quotient line**, with no numerical threshold on the bounded degree and no condition on how \(S\) meets \(Y\). In fact only the particular defect \(R_0\) in (5) there needs to be Cohen-Macaulay. No condition is imposed on the lower-dimensional parts of the evaluation failure. The result gives the exact integral class. It does not supply the sequence of central data and joined bundles at nonzero primitive coefficient.

Throughout this proof brackets mean integration divided by \(\int_X H^4\). Put \(\gamma(Z)=\langle H^2[Z]\rangle\) and \(t_Z=\operatorname{ch}_3(\mathcal O_Z)\). We use \(\kappa=12t/e,\ \epsilon=3/e\). Both are strictly less than one.

## A degree estimate inside the divisor

If \(Z\) is any reduced pure surface contained in the smooth polar divisor \(Y\) of class \(qH\), write \(A\) for the class on \(X\) extending the line of the divisor \(Z\) on \(Y\). The surface can have several components and singularities. The line exists since \(Y\) is smooth, and extension follows from [the ample divisor calculation](DIVISOR.md). We claim
\[
  [Z]=qHA,\qquad
  2\langle H t_Z\rangle=-q\big(\langle H^2 A^2\rangle+\gamma(Z)\big),
       \qquad q\langle H^2 A^2\rangle\ge-\epsilon\gamma(Z).            \tag{1}
\]
The identities use the ideal sequence on \(Y\) and \(\operatorname{ch}(\mathcal O_Z)=(1-e^{-qH})(1-e^{-A})\). We give details of the inequality since the twist depends only on the initial cuts.

The surface is a regular embedding in \(X\) with a normal bundle \(N\) in an exact sequence of lines of classes \(A,qH\), in that order. As in [the cut variation argument](MOVING_CUTS.md), the very general choice of cuts allows simultaneous first-order embedded lifts of \(Z\) under all changes of those cuts. That assertion applies to singular \(Z\) too. Use all relative Hilbert schemes, stratifying the reduced parameter spaces by generic smoothness of the maps to the parameter space of cuts. Exclude the closures of images of nondominating strata. At any remaining point the equation directions have tangent lifts, and one may choose a linear right inverse.

Write \(\mathcal P=\Theta^t\) on the ambient \(B\), let \(f_i\) be the equations of \(X\), and let \(K\) be the kernel on \(X\) of
\[
       \mathcal O_X^{16}\oplus
          (H^0(B,\mathcal P)\otimes\mathcal O_X)^{12}
                     \longrightarrow(\mathcal P|_X)^{12},\qquad
          (v,g_i)\longmapsto(df_i(v)+g_i|_X)_i .
\]
The first summand uses the constant tangent fields of the torus. There is a map \(K|_Z\to N\). Indeed the embedded lifts give maps of conormal sheaves to \(\mathcal O_Z\) on \(B\), linear in the equation directions, with values \(-g_i|_Z\) on the \(f_i\). Subtract these from the derivatives of the tangent fields. The difference vanishes on the \(f_i\) for a member of \(K\), giving the map. On the subbundle \(T_X\subset K\) it is the usual normal derivative. Thus it surjects at smooth points of \(Z\), and at **every** point it surjects after projection to \(N_{Y/X}|_Z\) since \(Y\) is smooth. It need not generate the entire normal bundle along a singular curve.

We verify that \(K\otimes\Theta^3\) is generated. Its subbundle given by \(v=0\) uses twelve copies of the evaluation kernel of \(\mathcal P\) restricted to \(X\). On the product this kernel is a quotient of a sum of the elliptic evaluation kernels pulled back one factor at a time. Indeed the kernel of a tensor product of evaluations is the sum of the kernels in each place. On an elliptic factor write \(L\) for the degree \(t\) line and \(J\) for the degree three line. The evaluation kernel of \(L\), tensored with \(J\), is generated. At a point \(p\) and for a section \(s\) of \(L\) vanishing there, multiply \(s\) by a section of \(J\) nonzero there. The product can also be written using sections of \(J(-p)\) times sections of \(L\). Indeed the degree-two pencil is free, and tensoring its evaluation sequence with \(L\) gives surjectivity on sections since \(t-2>0\). Subtract the two expressions to obtain the desired kernel section. The other factors are generated after the same twist.

To lift generators in the quotient \((\Theta^3|_X)^{16}\), take constant fields times sections of \(\Theta^3\) on \(B\). The derivatives of the equations multiplied by these sections lift from \(X\) to \(H^0(B,\mathcal P\otimes\Theta^3)\). This follows from the Koszul resolution, with first twist \(3\) and later twists at most \(3-t<0\), which have cohomology only in degree 16. Multiplication by sections of \(\Theta^3\) from sections of \(\mathcal P\) is onto on \(B\). Use a free two-section pencil inside the degree-three line on each elliptic factor and \(t-3>0\), then take tensor products. Thus the equation entries \(g_i\) after twisting can cancel all the derivatives. This proves generation.

It follows that a general resulting section of \(N\otimes\Theta^3\) has at most a finite zero scheme. On the smooth part it has two independent evaluations, and on the singular set of dimension at most one it has at least one. This dimension argument takes place on the reduced surface. The surface is Cohen-Macaulay, so the section is regular if its zero scheme is nonempty. Its second Chern number is therefore nonnegative. The two normal factors give
\[
                  (q+\epsilon)
           \big(q\langle H^2 A^2\rangle+\epsilon\gamma(Z)\big)\ge0 .
\]
This proves the inequality of (1).

## How the rank-one sheaf lifts

Suppose the remaining possibility in [the surface proof](SURFACE_DEFECT.md) persists at arbitrarily high orders. Thus \(V=0\) in that proof, \(q,W\) are fixed, \(R_0\ne\varnothing\), and (7) there holds. In (5) of that proof \(W_0\) is bounded and has local projective dimension at most one because the ideal of the Cohen-Macaulay surface \(R_0\) does. Compose the inclusion \(F_0^\vee(-k)\to G^\vee(-k)\) with the map to \(W_0\). With \(U=u-k\), the result has the form
\[
   0\longrightarrow F_0^\vee(-k)\longrightarrow W_0
                                \longrightarrow M(U)\longrightarrow0 ,
\quad
   0\longrightarrow i_*N_Y\longrightarrow M
                 \longrightarrow \mathcal I_{R_0}L\longrightarrow0 ,    \tag{2}
\]
where \(c_1(L)=-qH\) and \(N_Y\) is the restriction of a line of class \(-W\). These signs use the twist by \(Y\) in the dual of the divisor quotient. In particular \(M\) is a bounded family of rank-one sheaves, and
\[
                  c_1(M)=0,\qquad
                  \operatorname{ch}_2(M)=-[R_0]-qHW,\qquad
                  H\operatorname{ch}_2(M)=0 .                         \tag{3}
\]
Boundedness follows from bounded ideals and lines and extensions of bounded sheaves, by stratifying the parameter spaces so the complexes computing first Ext have constant ranks and commute with base change. The prior proof also bounds \(W_0\).

We need
\[
                    \operatorname{Ext}^2(M(U),W_0)=0
\]
for large \(U\). By Serre duality use the second Ext from \(W_0\) to \(M(U)K_X\). The local sheaf Ext degrees are at most one, and positive twists remove higher cohomology uniformly. More explicitly one fixed large twist generates all \(W_0\) with boundedly many generators. The kernels of the resulting presentations are bounded bundles by local projective dimension. Use the two-term resolutions to get the asserted vanishing.

Apply [the triangle lifting argument](MULTIPLE.md) to the rotation \(M(U)[-1]\to F_0^\vee(-k)\to W_0\). Its degree-one vanishing is exactly the one just proved. The given \(F\) over the joined base therefore carries a perfect lift of \(M\), after shifting and untwisting. This is a flat sheaf because its derived central restriction is a sheaf in degree zero. Locally cancel the surjections in a free resolution starting at the right end and use the fiber criterion for flatness from the left. Properness extends the assertion to the whole family. We do not infer that either term of the second sequence in (2) lifts on its own.

## A single period arc

Choose one complex tangent direction \(\lambda\) in the seven-dimensional disk for which **every rational divisor class on the center that stays of Hodge type to first order is polar**. Indeed the joint kernel for all seven directions is polar by [the degree-two test](DEGREE.md). For each nonpolar rational divisor the kernel is a proper linear subspace of directions. There are countably many of them. Use the period arc \(t_j=\lambda_j z\).

Restrict the lifted sheaves first to the full jet and then to this arc. Since the central \(M\)'s are bounded, existence at unbounded orders gives a single flat sheaf \(\mathcal M\) on the fourfold over \(\mathbb C[[z]]\) with central fiber satisfying (2) and (3) and the identities (7) of the surface proof. Here we only need the **second** sequence of (2). We include details on the conditions kept during this passage.

Take one large generating and acyclic twist and a bounded number of generators for the central sheaves. Their sections lift over all artinian orders by vanishing, giving points on finitely many relative Quot schemes, one for each Hilbert polynomial. The central conditions are constructible in these schemes. Indeed choose parameter spaces for the smooth divisors, the two lines on \(X\) and the bounded reduced surfaces. Keep the finitely many relevant Chern characters on connected strata of flat families, so the cohomology identities and \(R_0\ne\varnothing\) are retained. Use maps in the second sequence of (2), stratifying to compute Hom by vector bundles over each stratum. The conditions of composition zero and exactness are constructible by the map equations and flat stratification of images and cokernels. Project to the central Quot scheme. Equivalently one may keep all these variables just on the central fiber. None of them are imposed on higher coefficients.

Choose an affine chart and a locally closed central stratum meeting unbounded orders. Use the countable coefficient argument of [the compactness proof](DEGREE.md) over the field generated by the chart and all the given coefficients of the arc. This supplies one point over the complete ring with the stated central constraints. Pull back the universal quotient. The argument needs no compatible choices of the original bundles and no analytic approximation at this step.

## What can disappear from the surface

Let \(\mathcal T\) be the torsion of \(\mathcal M\) on the total space. The quotient \(\mathcal A=\mathcal M/\mathcal T\) and the torsion are flat over the discrete valuation ring since they have no \(z\)-torsion. The quotient is torsion-free of rank one. The total space is regular, so
\[
                      \mathcal A=\mathcal I_{\mathcal Z}\mathcal L
\]
with \(\mathcal L\) a line and \(\mathcal Z\) of codimension at least two. This is the inclusion into the double dual, using the [rank-one divisor correspondence](https://stacks.math.columbia.edu/tag/0EBM) and local factoriality. Let \(\mathcal Z'\) be the closure of the generic fiber, obtained by discarding the \(z\)-torsion of the structure sheaf. It is flat. Write \(Z'\) for its central fiber.

We claim the reduced components of \(R_0\) can be partitioned into two unions \(R_1,R_2\), possibly empty, such that
\[
          H[R_1]=\gamma_1 H^3,\qquad
          R_2\subset Y,\qquad \gamma_i=\gamma(R_i).                    \tag{4}
\]
The closed fiber of \(\mathcal T\) injects into \(i_*N_Y\) by flatness of the quotient and the torsion sequence in (2). Indeed it is torsion since the rank of the flat family of torsion sheaves on the fibers is zero. The divisor \(Y\) is integral since it is smooth and ample, hence connected. Every nonzero subsheaf of its line has generic rank one there.

If \(\mathcal T\ne0\), its central fiber is nonzero by properness and Nakayama. Thus \(c_1(\mathcal A_0)=-qH\). The central map \(\mathcal A_0\to\mathcal L_0\) is an isomorphism at the generic point of \(X\), since \(\mathcal Z\) has codimension at least two in the total space. Its kernel is precisely the torsion of \(\mathcal A_0\), namely \(i_*N_Y/\mathcal T_0\), of codimension at least two. Its image is \(\mathcal I_{R_0}L\) mapped into \(\mathcal L_0\). The line \(\mathcal L_0\) has class \(-qH\): the generic line and its ideal have the same first class on the generic fiber, and equivalently the determinant of \(\mathcal A\) on the regular total space is \(\mathcal L\) and commutes with flat restriction. Thus \(L\to\mathcal L_0\) is an isomorphism, by extension across codimension two and degree zero. Consequently \(\mathcal Z_0=R_0\) as schemes. Moreover \(\mathcal O_{\mathcal Z}\) is flat near the special fiber off \(Y\) because the indicated kernel vanishes there. Hence \(Z'\subset R_0\) and agrees with it off \(Y\). At each generic point of a component of \(R_0\) the length of \(Z'\) is zero or one.

Take \(R_1\) to be the components occurring in the surface cycle of \(Z'\). Their class stays of Hodge type along the arc to first order. Indeed the flat structure sheaf has a perfect resolution on the regular total space, and its second character at the center is exactly \([R_1]\). Apply [the first-order restriction](DEGREE.md) and invert cup product by \(H^2\) on \(H[R_1]\). The resulting rational divisor stays of Hodge type and is therefore polar by the choice of \(\lambda\). This proves the first assertion of (4), and the other components are contained in \(Y\).

If \(\mathcal T=0\), the generic ideal has no surface cycle. Its degree would be \(-\langle H^2\operatorname{ch}_2(M)\rangle=0\) by (3) and constancy of the Hilbert polynomial with trivial numerical determinant. Hence its support has dimension at most one. Off \(Y\) the central map to the double dual line is injective since \(M\) is torsion-free there and the map is generically nonzero. Thus \(\mathcal Z\) is again flat there near the special fiber. Its central zero set contains \(R_0\) there since any inclusion of \(\mathcal I_{R_0} L\) into a line factors through \(L\). A component of \(R_0\) outside \(Y\) would therefore give a surface in the special fiber of the flat projective closure \(\mathcal Z'\), contradicting the dimension of its generic fiber. Now take \(R_1\) empty. This proves (4) in both cases.

## Contradiction

Write \(A=0\) for \(R_2\) empty and otherwise use its line in (1). By (4) and the first equation of (7) in the surface proof,
\[
             W=-A-(\gamma_1/q)H,\qquad
                       \langle H^3 A\rangle=\gamma_2/q .
\]
Put \(D_2=q(\langle H^2 A^2\rangle+\gamma_2)\ge(q-\epsilon)\gamma_2\) by (1). The second equation of (7) gives
\[
         2\langle H t_{R_0}\rangle
             =D_2+q\gamma_1+2\gamma_1\gamma_2/q+\gamma_1^2/q .
\]
On the other hand the exact sequence for a reduced union gives \(t_{R_0}\le t_{R_1}+t_{R_2}\) up to an effective curve class on the right. Use (8) in the surface proof for \(R_1\) and (1) for \(R_2\). The upper bound for the same left side is
\[
                                \kappa\gamma_1-D_2 .
\]
This is impossible since \(q>\kappa,\epsilon\) and \(\gamma_1+\gamma_2>0\). Thus the remaining case cannot persist. The branches already settled in [the surface proof](SURFACE_DEFECT.md) recover the exact integral class.

[Check 164](receipts/164_inside.json) tests the two possible torsion specializations on modules, the degree identities, the normal-section dimension count and the strict gap including the cases when one of the two unions is empty. The lifting proof uses existence only and does not reconstruct \(y_h\) from its cohomology class.
