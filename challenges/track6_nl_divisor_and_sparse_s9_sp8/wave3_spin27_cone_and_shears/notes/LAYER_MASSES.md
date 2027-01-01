# What survives matrix loops in the real conormal model

We can still constrain the model in [the incidence proof](CONORMAL.md) when a loop acts by an arbitrary matrix. For the primitive arrows, **both extreme multiplicities must be at least two**. This restriction has no height bound. A separate calculation with just the traced returns gives all nine layer masses, two plane angle moments and a lower bound on the first possible lattice parameters. The latter calculation allows multiple arrow labels.

## The equations that survive tracing

Suppose first that the slopes are proportional to \(H\otimes(2P_U-I)\), with real orthogonal projections on \(\mathbb R^8\), on the marked torus in the second chart. Use positive ranks \(p_U\) including multiplicities. The common scale is irrelevant. Assume the five independent active curvature equations are soluble at a generic tuple. This is necessary both in the [dense-direction test](DIRECTIONS.md) and for an irreducible square-zero equality case. As there, generic equations may be taken in a field containing five independent parameters. For a single dense ray, apply that argument before taking traces.

Two distinct real orthogonal projectors differ by rank one precisely for a consecutive inclusion. Indeed one of them dominates the other and the range of the smaller then lies in the larger. On an edge \(U\subset W\) put \(R_e=P_W-P_U\), a rank-one projector. The products returning along that edge are multiples of its scalar two-form after taking trace, with opposite signs at its ends. This follows by passage to a splitting cover for projectively flat bundles. Every degree-one arrow of the difference line comes from the quotient surface of that rank-two change, and its return is in the one-dimensional top cohomology of the surface. The trace sign is graded cyclicity. Arbitrary matrix loops contribute commutators with zero trace.

The two spatial blocks at a vertex are disjoint. The return from below is supported on \(U\) and the one from above on \(U^\perp\). Use the anticommutator of \(2P_U-I\) with \(C_j\) and divide out the common scale. There are edge vectors \(t_e\) with five components satisfying
\[
 \begin{aligned}
     \sum_{e\ {\rm into}\ W}(t_e)_j R_e&=p_W P_W C_j P_W,\\
     \sum_{e\ {\rm out\ of}\ U}(t_e)_j R_e&=p_U (1-P_U)C_j(1-P_U).
 \end{aligned}                                                        \tag{1}
\]
The same vector occurs at the two ends. These are linear requirements. For example one can project the field of the generic solution linearly onto the five coordinate coefficients by extending the independent parameters to a vector space basis. Equivalently each right side has to be in the column span of the same numerical matrix by independence. No assumption that the original arrows vary linearly is being made.

For the primitive conormals before a common pullback, \(p_U=m_U d_U^2 h^{8-k}/d_{\rm full}\) in dimension \(k\), where \(m_U\) is the coefficient multiplicity and \(d_U\) the Gram determinant of the primitive lattice in \(U\). This follows from the two restricted polarization degrees, as in [Wave 2](../../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md). Only ratios of these masses are used.

## The nine masses

Write \(x_U=(\operatorname{tr}P_U C_j)_j\) and \(b_U=\sum_j\operatorname{tr}(P_U C_j P_U C_j)\). Let \(P_k,A_k,B_k\) be the rank-weighted sums of \(1,|x_U|^2,b_U\) over level \(k\). The following recurrences are forced,
\[
 \begin{split}
 B_{k+1}&=B_k+5(8-2k)P_k,\\
 B_{k+1}&=A_{k+1}+A_k,\\
 A_k+2 B_k&=k(k+2)P_k.
 \end{split}                                                         \tag{2}
\]
Indeed contracting each edge in (1) against the five \(C_j\) and summing from either end gives the first line. In the same contraction the edge contributes \(t_e\cdot(x_W-x_U)\). Taking the spatial trace of (1) gives the second line. For the third use \(\sum_j(v^t C_jv)^2=|v|^4\) and take the fourth moment of a standard Gaussian vector in \(U\).

Since \(A_0=B_0=0\), nonzero masses require \(P_0>0\). Normalize \(P_0=1\). The [exact table](../receipts/12_layers.json) is

| Dimension | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| \(P_k\) | 1 | 40 | 460 | 2008 | 3430 | 2008 | 460 | 40 | 1 |
| \(A_k\) | 0 | 40 | 1200 | 9240 | 21280 | 9240 | 1200 | 40 | 0 |
| \(B_k\) | 0 | 40 | 1240 | 10440 | 30520 | 30520 | 10440 | 1240 | 40 |

The total rank is 8,448 times the bottom rank. All nine levels must occur. In particular a missing layer cannot be supplied just by taking different loop matrices.

## The first two levels

For a unit vector \(v\) let \(x_v=(v^t C_jv)_j\). On its line \(P_v=vv^t\), and the unique return from below in (1) fixes the edge vector as \(p_v x_v\). The bottom gives
\[
 \sum p_v (x_v)_j P_v=C_j,\quad
 \sum p_v P_v=5 I,\quad
 \sum p_v x_v x_v^t=8 I_5 .
\]
The second identity follows by multiplying by \(C_j\) and summing, since \(\sum (x_v)_j C_j v=v\). The third is the trace pairing with \(C_l\).

Each normalized line mass satisfies \(p_v\le5/2\). Fix a unit \(v\) and set \(a=(v^t w)^2,\ s=|P_{\mathbb H v}w|^2=(1+x_v\cdot x_w)/2\) at each unit line \(w\). The weighted sums of \(1,s,s^2,a,sa\) are \(40,20,12,5,3\). Also \(0\le a\le s\). Sum the square
\[
                        (-1/10+s/6+a/3)^2
\]
and replace \(a^2\) by its upper bound \(sa\). This gives at most \(2/5\), and the value at \(w=v\) is \(4/25\). This proves the bound, including multiplicity. On the integral \(E_8\) lattice a line of primitive squared length \(q\) therefore requires \(m_v q^2\le(5/2)h m_0\).

For a plane \(W\) let \(\lambda_W=1-|P_{\mathbb H v}w|^2\) in an orthonormal basis \(v,w\). This value is independent of the basis since \(|x_W|^2=4-4\lambda_W\). Also \(b_W=2+2\lambda_W\) by (2) applied pointwise. We get
\[
                   \sum_W p_W\lambda_W=160,\qquad
                   \sum_W p_W\lambda_W^2=80.                           \tag{3}
\]
The first identity uses \(A_2\). For the second, sum \(\lambda_W\, t_e\cdot x_v\) on incidences of a line and a plane. At a line, \(\lambda_W=\operatorname{tr}((1-P_{\mathbb H v})R_e)\), so (1) gives \(-4p_v\) by \(\sum(x_v)_j C_j=2P_{\mathbb H v}-I\). At a plane, \(x_v=x_W-(\operatorname{tr}C_j R_e)_j\), giving \(p_W\lambda_W(2-6\lambda_W)\). The sum is \(-160\), proving (3). Thus when weighted by \(p_W\lambda_W\) the mean positive angle parameter must be \(1/2\).

### The shortest \(E_8\) shell cannot suffice

A plane with positive mass must have at least two line neighbors, since evaluating the incoming equation on just one such line gives zero on the left and a nonzero vector on the right. With exactly two, evaluating the binary equations across the two directions makes \(v^t C_jw=0\) for all \(j\). This forces orthogonality and a common quaternionic line by the Clifford identities, hence \(\lambda_W=0\).

In the standard even coordinate and half-coordinate \(E_8\) marking, two of the 120 shortest unoriented rays are orthogonal or have normalized inner product of absolute value \(1/2\). Orthogonal roots span a plane containing just two root rays. Three or more require an equilateral triangle. For such a pair the normalized \(x_v\cdot x_w\) is 0 or 1. The [finite check](../verify_12_layers.py) enumerates all 7,140 pairs. For nonorthogonal unit vectors the plane parameter is
\[
          \lambda_W=\frac{1-|P_{\mathbb H v}w|^2}{1-(v^t w)^2}.
\]
The only nonzero possibility for the triangles is \(2/3\), contradicting (3). This excludes the root-only support even with matrix loops and arbitrary labels subject to (1). It also forces \(h m_0\ge32/5\) in the primitive \(E_8\) model, since the next squared length is four.

## One copy at either extreme is impossible at any height

Use now the primitive arrows and the separate cancellation for unsaturated pairs of [the incidence proof](CONORMAL.md). Keep arbitrary matrix loops. Suppose \(m_0=1\). Use primitive, possibly nonunit vectors in this paragraph and the notation of the incidence proof, in particular \(C=\sum a_j C_j\), \(q_v=v^t C v\). The traced return at the line gives
\[
                         F_v G_v=m_v q_v
\]
as a scalar on the bottom. Thus every \(G_v F_w\) is nonzero. Consequently every pair spans a present plane and is saturated. In any plane the supported rays are a pair or a unimodular triangle, since all pairs of primitive vectors must have determinant of absolute value one.

As before let \(D_v=B_{Wv}A_{vW}\) for the downward return at the plane and \(\ell_v(x)=\det(v,x)\) in a lattice basis of the plane. Taking trace gives
\[
 \sum \operatorname{tr}(D_v)\ell_v^2=m_W C|_W.
\]
For a pair or triangle these squares are independent. Write \(h_v=\operatorname{tr}(D_v)/m_W\). For an orthogonal pair these are \(q_w,q_v\). For \(v,w,u=w-v\) they are \(q_w-c,q_v-c,c\), with \(c=v^t Cw\).

One more trace is needed because loops may change the matrices \(D_v\). In coordinates adapted to the two spatial factors, denote the loop at the plane, evaluated on a spatial vector \(x\) in either block, by \(X_W(x),Y_W(x)\). Both \(X_W(v),Y_W(v)\) commute with \(D_v\). Indeed in the mixed equation on the edge the only length-two paths use an endpoint loop, since the levels differ by one. The nonloop class comes from the quotient surface in the direction of \(W\) perpendicular to \(v\). Multiplying by scalar one-forms off that surface is injective on the complementary scalar directions, by the product decomposition after an isogeny. The equation therefore intertwines the loop evaluations along \(v\) across the edge, in both directions. Their compositions commute as claimed.

Multiply the plane return equation by \(D_v\), evaluate on \(v,x\) and take trace. The loop term is a trace against a commutator \([X_W(v),Y_W(x)]\), which vanishes by commutation and cyclicity. The analogous term vanishes if the blocks are interchanged. Hence
\[
       \sum_{w\ne v}\operatorname{tr}(D_v D_w)\ell_w(v)\ell_w(x)
                        =\operatorname{tr}(D_v) C(v,x).
\]
The at most two other covectors are independent. Comparing with the scalar equation yields
\[
      m_W h_v h_w=\operatorname{tr}(D_v D_w)
                 =\operatorname{tr}(G_v F_w G_w F_v)
                 =m_v m_w q_v q_w .                                   \tag{4}
\]
The middle equality uses the two distinct-endpoint products through the bottom and the plane. This is where the primitive-arrow assumption enters.

A pair still has \(\lambda_W=0\). In a triangle use all three equations (4). Each \((h_v/q_v)^2=m_v^2/m_W\), so each linear form \(h_v\) is a constant multiple of \(q_v\) for the independent parameters. If all three \(q\)'s are proportional, then \(v^t Cw\) is proportional to \(q_v\) too. This puts \(w\) in \(\mathbb H v\), since the span of the five \(C_j v\) has orthogonal complement inside \(\mathbb H v\). Again \(\lambda_W=0\).

Otherwise choose two independent ones \(q_v,q_w\) after signs. Then \(q_w-h_v=q_v-h_w\) gives \(h_v=-q_v,\ h_w=-q_w,\ c=q_v+q_w\). Write \(p=|v|^2,\ q=|w|^2,\ a=v^t w\). The five-vector of \(c\) has dot products \(pa,qa\) with those of \(q_v,q_w\), respectively. Subtraction gives \((p-q)(p+q-a)=0\), so \(p=q\). Its squared length is \(2pa\). Since \(q_{w-v}=-c\), we obtain \(4(p-a)^2=2pa\), forcing \(a=p/2\). Thus the normalized \(x_v\cdot x_w=-1/2\), giving \(\lambda_W=1\). Now all nonzero angles have value one, again contradicting (3). This proves the bottom restriction. Exchanging the two factors and using the annihilator lattice interchanges the top and bottom and replaces the projections by complements, giving the other restriction.

The argument for one extreme uses no restriction on the heights or on the other multiplicities. With both extreme spaces of dimension at least two, the last scalar factorization in (4) need not hold. The loopless case is covered separately by [the incidence argument](CONORMAL.md).
