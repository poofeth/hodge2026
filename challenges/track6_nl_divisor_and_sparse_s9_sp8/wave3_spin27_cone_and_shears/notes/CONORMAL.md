# Why the loopless conormal model fails even on the mixed ray

## Scope and input equations

Take the rational eight-space and symmetric chart of [the direction argument](DIRECTIONS.md). Use finitely many rational subspaces \(U\), any multiplicities, and the primitive arrows for consecutive inclusions of \(U\) and their reverse annihilator inclusions. Use the full Ext products, without loops, on the original subtorus objects or their common transform. This is the model of Wave 2 [LAYERS](../../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md). The conclusion applies also when loops act by scalar one-forms on each vertex and hence can just be deleted from the returning equations. The proof does not cover arbitrary matrix loops, extra intersection labels on covers, or an arbitrary abstract solution of only the diagonal equations.

**Claim.** No nonempty system in this model solves the square on the specified dense direction. No irreducible square-zero equality case with zero first character exists in it. This uses [independent variation](DIRECTIONS.md) together with the mixed-length and equal-length calculations of Wave 2. Here are details of how the hypotheses enter and of the exclusion after variation.

Write \(A=\mathbb C^8/\Lambda[i]\) for the real lattice with its Gaussian extension. The objects before transform are \(\mathcal O_{A_U}\boxtimes\mathcal O_{\widehat A_{U^\perp}}\) on \(A\times\widehat A\). Twist by positive forms \(I,hI\) on the two factors, with \(h>0\) rational and the forms integral on the corresponding lattices. The transform slopes are \(-P_U,-P_{U^\perp}/h\). Indeed restriction of the Poincare kernel computes the transform on the subtorus and pulling back by its restricted polarization gives copies of the inverse line. The resulting bundles are projectively flat and simple by the [Poincare equivalence](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/BDBEBAC584BE15236C2D62C383A34245/S002776300001922Xa.pdf/duality-between-dx-and-with-its-application-to-picard-sheaves.pdf). Thus they are stable, since their unitary scalar-curvature connections give a polystable splitting and simplicity leaves one summand.

Rescale the second tangent block by \(\sqrt h\) and add \(I/2\) to both slope blocks in these unitary frames. The result is \(H\otimes (I/2-P_U)\). This central shift is legitimate on the original Ext algebra. It adds a common scalar to each Atiyah evaluation and commutes with every arrow. The endomorphism connections are unchanged. The shifted characters of each factor have rational coefficients up to the common degree normalization, directly from these projectively flat slopes. One need not assume the larger Ext algebra on a splitting cover has the same arrows. Discarding scalar loops in the claim is done before applying the generic test. The remaining square has the same diagonal and mixed products, since a consecutive pair of vertices has no two-step path without a loop.

For clarity about products, a codimension-one inclusion uses the normal boundary from the divisor exact sequence on one factor and restriction on the other. Reverse these roles for the opposite arrow. Orient lattice flags, using the primitive generator extending each smaller orientation to the larger one. Consecutive arrows have one-dimensional Ext in each direction. Between distinct endpoints at distance two, the first nonzero sheaf Ext is in degree two and is a line on each component of the intersection. These facts follow by the Koszul resolution on the linear covers. The first nonvanishing degree uses exactly the regular equations left on the target. Its global classes are detected on the components, since all lower sheaf Ext vanish. Two increasing steps multiply by the determinant of their oriented quotient basis, independent of the middle space. Reversing both steps introduces a common sign. At equal-dimensional endpoints the paths go through meet or join. In a saturated quotient with oriented basis \(u,w\), they use \(u^*,w\) and \(w,-u^*\), respectively. Interchanging two odd classes cancels the minus. This gives the ordinary coefficient square between distinct endpoints.

For an unsaturated pair the two products vanish separately if their sum vanishes. In the rank-two quotient the index \(d>1\) of the two primitive generators gives \(d^2\) components of the Gaussian intersection. The two primitive annihilators have the same index, since in a lattice basis they are the primitive rows rotated by a quarter turn. The meet path is supported on the identity component in the first factor and is nonzero on every component in the second. The join path reverses these roles. This follows by restricting to each translated transverse coordinate chart, with the intermediate subtorus present or absent there. Testing a nonidentity component in just one factor proves the assertion. If a path is missing its coefficient is zero.

For an edge with orthogonal lift \(v\) of the primitive quotient generator and \(r=v^tv\), the dual lift is \(v/r\). With \(P_e=vv^t/r\), the return has coefficient \(P_e/r\) at the larger vertex and \(-rP_e/h\) at the smaller, up to one common nonzero constant. The normal boundary followed by restriction gives infinitesimal normal motion on the smaller subtorus. In reverse order it gives the scalar boundary from the quotient elliptic curve. The Poincare transform interchanges translations and flat twists. On the block with polarization \(hI\) an infinitesimal flat twist before transform contributes the inverse polarization factor \(1/h\) after transform. The relative sign comes from interchanging the two odd factors. This gives the stated two coefficients, as in [FIVEPLANE, Sections 2 and 3](../../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md). All comparisons can absorb a single nonzero constant into the arrows.

## Why the coefficients can be treated as independent

If either proposed system exists, [the direction argument](DIRECTIONS.md) gives a solution on the same support over a field with five algebraically independent active entries \(a\). Extend to an algebraic closure as needed. Write
\[
 C=\sum a_j C_j,\quad C^2=\mu I,\quad t_v=(v^t C_j v)_j,\quad
 q_v=a\cdot t_v,\quad p_v=v^tv .
\]
For the five displayed matrices \(|t_v|^2=p_v^2\). Identify \(\mathbb R^8\) with \(\mathbb H^2\) using the four off-diagonal blocks \(I,JI,XJ,ZJ\) and the diagonal difference. Then \(\sum (t_v)_j C_j=p_v(2P_{\mathbb H v}-I)\), by quaternion multiplication. In particular \(q_v\ne0\) for every nonzero rational \(v\).

The part of the return at \(U\) from smaller spaces has to yield \(P_U C P_U\) in the normalization above. The part from larger spaces has to yield \(h(I-P_U)C(I-P_U)\). These have separate supports. A smallest vertex of positive dimension would violate the first requirement by evaluation at a nonzero rational vector in it. Thus the bottom is present, and it must have incident lines.

Use coefficient matrices \(F_v:v\to0,\ G_v:0\to v,\ A_{vW}:W\to v,\ B_{Wv}:v\to W\), where \(v\) is a primitive line generator up to sign, \(W\) a plane. Write \(m\) with subscripts for multiplicities. We obtain
\[
 \sum_v F_vG_v\otimes vv^t=hI_{m_0}\otimes C,\qquad G_vF_v=q_v I_{m_v},
 \qquad G_vF_w=-A_{vW}B_{Ww}\quad(v\ne w),                          \tag{1}
\]
where \(W\) is their span. Also \(\sum_vF_vA_{vW}=\sum_v B_{Wv}G_v=0\). In plane lattice coordinates let \(\ell_v(x)=\det(v,x)\) and \(D_v=B_{Wv}A_{vW}\). The plane equation reads
\[
                 \sum_{v\subset W}D_v\otimes\ell_v^2=I_{m_W}\otimes C|_W .
                                                                         \tag{2}
\]
Indeed \(\ell_v\) evaluates to one on a complementary primitive generator, giving the required squared dual. Unsaturated pairs have \(D_vD_w=D_wD_v=0\).

## The plane calculation and the residual

On each simple subquotient of the algebra of the \(D_v\) choose a nonzero operator whose primitive vector has maximal length in auxiliary Euclidean lattice coordinates. Other nonzero operators contributing to (2) multiplied by this one on the right have determinant one with it, after signs. Their vectors are \(w_0+nv\) and their projected coefficients along \(v\) lie strictly between \(-1\) and 1. Thus there are at most two. At most three distinct binary squares occur and they are independent, by the quadratic Veronese embedding. Every operator preserves the image of the chosen one and acts by a scalar there. Simplicity makes that image the whole subquotient. Thus a composition flag suffices for all plane product traces.

Each scalar support is either a saturated orthogonal pair with \(v^t C_jw=0\) for all \(j\), or a saturated triangle \(v,w,w-v\) after signs. In fact a single support fails on evaluation at its own ray, and three pairwise unimodular rays have the indicated form. A pair has the stated mixed condition by (2), which implies ordinary orthogonality and a common quaternionic line. The scalar entries \(h_{W,v}\) at a pair are \(q_w,q_v\). On a triangle they are \(q_w-c,q_v-c,c\) in the given order, where \(c=v^t C w\). In trace sums let \(W\) include this label and \(m_W\) count its occurrences. Set \(H_{W,v}=\operatorname{coeff}_a(h_{W,v})\), a rational five-vector.

At one line put \(p=p_v,\ t=t_v,\ \pi=I-vv^t/p,\ b_W=\pi w\) with \(w\) a complementary label vector. Taking the return trace gives
\[
          \sum_W m_W h_{W,v} b_W b_W^t=h m_v\pi C\pi .                 \tag{3}
\]
Multiply the bottom equation on opposite sides by \(G_v,F_v\) and trace. For \(w\ne v\), (1) gives \(\operatorname{tr}(G_vF_wG_wF_v)=\operatorname{tr}(D_wD_v)\). The result is
\[
 m_v q_v^2 vv^t+
 \sum_W m_W h_{W,v}\sum_{w\ne v\text{ in }W}h_{W,w}ww^t=h m_vq_v C .
\]
In the inner sum including \(v\), the expression is
\((b_W^t C b_W)vv^t+q_v b_W b_W^t-(v^t C b_W)(v b_W^t+b_W v^t)\)
by the displayed pair and triangle coefficients. Evaluate on \(v,v\), use (3) and \(\operatorname{tr}((\pi C\pi)^2)=6\mu+(q_v/p)^2\). This gives
\[
        \sum_W m_W h_{W,v}^2=m_v(6h\mu+q_v^2),\qquad
        R_v=\sum_W m_W H_{W,v}H_{W,v}^t-m_v(6hI+tt^t)=0 .             \tag{4}
\]
The second assertion is where independent variation matters. Once a finite flag is chosen over the extension field its label vectors are rational and its multiplicities are integers. There are no unknown functions of \(a\) left in \(R_v\).

## From mixed lengths to one length

We give the reduction to clarify how the scalar test in [MIXED](../../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md) applies over this field. The ordinary coefficient square is block diagonal and commutes with the arrow matrix. Decompose by its generalized eigenvalues. On each component meeting a line, the bottom occurs by (1). The trace there gives an eigenvalue \(a\cdot d\) for a rational vector \(d\). The trace at the line therefore gives \(s_v=m_v t_v+\sum m_WH_{W,v}=m_v d\) on this component. Spatial trace at the bottom gives \(\sum m_v p_v t_v=0\). Summing components yields \(\sum p_v t_v s_v^t=0\).

At one triangle corner with squared lengths \(p,q,r\) use
\[
 x=(q+r-p)/2,\quad D=pq-(p+q-r)^2/4,\quad L=pq-|v^*w|^2 .
\]
Here the star uses the quaternionic inner product. Both determinants \(D,L\) are independent of the corner, with \(0\le L\le D\). On pairs use \(x=q,D=pq,L=0\). With \(H=H_{W,v}, z=t\cdot H,\ y=H\cdot H\), expansion gives
\[
 z=px-2L,\quad y=x^2+L,\quad |b_W|^2=D/p,\quad
 p^2 H\cdot t_{b_W}=D^2+(D-px)(2L-D).
\]
In particular \(p^2 H\cdot t_{b_W}+Dz=2px(D-L)\). Taking (3) coefficientwise, spatial trace, trace on \((\mathbb H v)^\perp\) and contraction with the five \(C_j\) give, with weights \(m_W\),
\[
 \sum z=t\cdot s_v-m_vp^2,\quad \sum Dz=-h m_vp^2,\quad
 \sum Lz=-4h m_vp^2,\quad \sum x(D-L)=15h m_vp .
\]
For the last identity the Clifford contraction is \(\sum H\cdot t_{b_W}=31h m_v\), since \(5(8-2)+1=31\). Put
\[
 Y=4p^2z-10Dz+10Lz+2px(D-L)+5z^2-p^2y .
\]
The weighted sum at \(v\) is \(4p^2 t\cdot s_v+(5tt^t-p^2I):R_v\), with the Frobenius inner product. Divide by \(p\) and sum over \(v\). Centrality and (4) give zero. Pair terms cancel. Summing at the three corners of a triangle by substitution gives
\[
          -5L\left((p-q)^2/r+(q-r)^2/p+(r-p)^2/q\right).
\]
All these rational numbers are nonpositive, so every triangle with \(L>0\) is equilateral.

A plane on two distinct quaternionic lines has only such equilateral labels. Its lattice determinant \(3p^2/4\) fixes the length, and its norm form has exactly the three rays of that length. The three returning operators are invertible by their nonzero flag entries. Any additional ray is unsaturated with at least one of the three by reduction modulo two, so both its arrows vanish by separate cancellation with an invertible return. Thus \(M_vM_w=0\) for \(M_v=F_vG_v\) if the lengths and quaternionic lines both differ. For \(v,z\) on the same quaternionic line with different lengths, multiply (1) on opposite sides by \(M_v,M_z\) and trace on \((\mathbb H v)^\perp\). This gives
\[
 \sum_w |P_{(\mathbb H v)^\perp}w|^2 M_vM_wM_z=-4h(q_v/p_v)M_vM_z .
\]
Every contributing middle ray on the left would need both lengths. Hence all products between different lengths vanish. By (1) this also kills \(G_vF_z\) there.

Apply the same plane reduction now with zero products between different lengths. Each label is an equal-length orthogonal pair or equilateral triangle. The two types cannot coexist in one plane, by \(p^2\ne3q^2/4\) for positive rational \(p,q\). Each type fixes the support by the lattice norm. Extra arrows vanish using mixed products with a different length or an unsaturated partner, as above. Equation (2) makes the surviving returns scalar identities. The spans of the images of \(M_v\) for different lengths are a direct decomposition of the bottom, since (1) expresses its identity as a linear combination of the \(M_v\), which kill the other spans. Restrict to one length.

## The last contradiction

Here we include the third-product argument of [FRAMES](../../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md). Divide vectors by \(\sqrt p\) for their common original squared length \(p\). Use \(t_v,q_v,L,h_v\) for unit-vector versions and put \(P_v=M_v/p,\ \rho=h/p^2\). Then
\[
  P_v^2=q_vP_v,\qquad \sum P_v=0,\qquad
  \sum P_v\otimes vv^t=\rho I\otimes C .
\]
In a triangle choose \(v^tw=1/2,\ u=w-v\). Then \(L=1-|v^*w|^2\) and \(b_W=w-v/2\). At \(v\) the coefficient vector is \(t_{b_W}-t_v/4\), with dot products \(1/2-2L,\ 3/8+L/2\) against \(t_v,t_{b_W}\). In a pair both dot products are one. Write \(J_0\) for the pair weight and sum triangles with weights \(m_W/m_v\). Equation (3) gives
\[
 J_0+\sum \tfrac34(1/2-2L)=-\rho,\quad
 J_0+\sum(3/8+L/2)=31\rho,\quad \sum L(1/2-2L)=-4\rho .
\]
It follows that \(\sum L=16\rho,\ \sum L^2=6\rho\). Thus positive angles occur and their mean with weights proportional to \(m_W L\) must be \(3/8\).

For any such triangle (1) and the scalar plane returns give \(P_vP_uP_w=-h_uP_vP_w\), and \(\operatorname{tr}(P_vP_w)=m_Wh_vh_w\ne0\). Multiply the normalized bottom equation on the left and right by \(P_v,P_w\) and evaluate at \(v,v\). All nonorthogonal intermediate coefficients other than the endpoint \(v\) are \(1/4\). Hence
\(\sum_{z\perp v}P_vP_zP_w=(3-4\rho)q_vP_vP_w\).
There is the corresponding equation at \(w\). A common orthogonal partner cannot contribute since it would lie on both quaternionic lines. At \(v,w\) the endpoint coefficients are \(1/2\), the other nonorthogonal ones \(1/4\) except \(-1/4\) at \(u\), since the negative choice forces \(|z^t(v-w)|=1\). Substitution gives
\[
                      (4\rho-2)(v^t Cw-q_v-q_w)=0.
\]
The second factor would force \(t_{w-v}=-t_v-t_w\), hence \(L=3/4\). This value for all positive angles contradicts the required mean. Thus \(\rho=1/2\).

Write \(e_v=P_v/q_v\). For an orthogonal participating pair \(v,z\) we have \(q_v=q_z\), and \(e_v,e_z\) commute. Indeed the relations \(\sum F_jA_{jW}=\sum B_{Wj}G_j=0\) identify the two columns and the two rows up to sign. Thus \(P_vP_z=F_v A_{vW} B_{Wv}G_v/p^2=P_zP_v\). Put \(E_{vz}=e_v e_z\), zero for a missing pair. The spatial evaluation at \(v,v\) with only the left multiplier now gives \(e_v=\sum_{z\perp v} E_{vz}\).

Since \(e_v e_w\ne0\), there are frames \((v,z),(w,r)\) with \(X=E_{vz},Y=E_{wr},XY\ne0\). Every cross pair contributes by commutation within each frame. The four real inner products have magnitude \(1/2\). Make the first three positive, leaving \(z^tr=-1/2\). Otherwise the cross matrix has norm one, but the projection norm between these quaternionic lines is \(|v^*w|<1\).

Put \(k_j=-h_j/q_j\) on the triangle. Then \(X e_u Y=k_u XY\ne0\). A contributing frame \((u,s)\) must have \(|s^tv|=|s^tw|=1/2\) with equal signs by \(s\perp u\). Orient both positively. Applying the same strict cross norm bound with each old frame gives \(s^tz=s^tr=1/2\). Thus \(s=z+r\) is unique. The identical uniqueness argument at either other corner, using the same three geometric frames, gives for \(Z'=E_{us}\)
\[
 XZ'Y=k_u XY,\qquad YXZ'=k_v YZ',\qquad XYZ'=k_w XZ' .
\]
Reduce \(XYXZ'Y\) in two orders to get \((XY)^2=k_vk_w XY\). Using \(z,w\) instead of \(v,w\) keeps \(X,Y\) unchanged. With \(c=v^t Cw,\ c'=z^t Cw\), this gives
\[
                         (c-c')(c+c'-q_v-q_w)=0 .
\]
The first factor is nonzero because \(v-z\) cannot be orthogonal to all \(C_jw\). Their common orthogonal space lies in \(\mathbb H w\), disjoint from the other line. The second gives \(t_{w-v}=-t_{w-z}\), so \(w-v,w-z\) are quaternionically orthogonal. Write \(z=v a_0\) for a unit imaginary quaternion and \(v^*w=(1+a_0)/2+b_0\) with \(b_0\perp1,a_0\). Expanding \((w-v)^*(w-z)=0\) gives \(b_0(1-a_0)=0\). Thus \(b_0=0,\ L=1/2\). This for every positive angle contradicts the required \(3/8\), finishing the exclusion.
