# Local orthogonality at a rank-seven pole

The [five-neighbor condition](POLES.md) can be imposed separately on each connected group of regular neighbors. A square through a lower-rank vertex can connect the global graph yet contribute nothing to this local test.

At a rank-seven pole \(Z\) keep the regular neighbors actually incident by nonzero arrows in either orientation. Connect two of these neighbors when they have a second middle vertex besides the pole, using the underlying undirected steps. It is safe to use every available alternative on the support. Call the resulting connected groups clusters. If the [critical inverse](POLES.md) gives equality with positive mass for an irreducible square-zero input, **every nonempty cluster needs at least five regular neighbors, and their projected rows must have rank five**. More precisely, the condition applies on the split input with individual flat types, even separately at each type over \(Z\). One may group directions and allow extra links among them to get a weaker necessary test.

We first prove the matrix statement, which applies without taking the critical inverse. All multiplicity spaces may have arbitrary finite dimensions. Matrix loops are allowed.

## Restricting the incident directions

Use the symmetric chart of [the square partition](TURNS.md). At a vertex fix a nonzero real spatial covector \(k\), using the Euclidean identification with a vector. Each incident edge of direction \(u\) uses a surface form space \(u\otimes\mathbb C^2\). Call it active if \(k^t u\ne0\). Group the active edges in any way such that for two edges \(e,f\) in different groups we have
\[
                         B_f A_e=0                                    \tag{1}
\]
for every pair of labels, with \(A\) denoting incoming matrices and \(B\) outgoing ones. Require (1) in both orders. Edges of the same direction are kept together. The unique-path condition for split lines gives (1) when the two neighboring slopes have no other middle slope, including in the presence of intermediate flat twists, by [the independence of products](TURNS.md).

At the vertex let \(Z(s,\lambda)\) be the loop matrix evaluated on spatial \(s\) and a color covector \(\lambda\in(\mathbb C^2)^*\). We use three facts from the square.

1. Evaluations annihilating the direction of an edge move past that edge, using the opposite endpoint loop. There are no triangles. Multiplication by transverse forms on the arrow labels is injective.
2. All \(Z(s,\lambda)\) with a **fixed** \(\lambda\) commute. Every returning two-form is in \(\Lambda^2(u\otimes\mathbb C^2)\), which vanishes on two such covectors.
3. The commutator of \(Z(k,\lambda)\) with any \(Z(s,\eta)\) is a sum of terms \(A_g B_g\) on active edges only. The evaluation with \(k\) kills all inactive returns.

These statements hold as well on stable projectively flat types when the products (1) hold. On a common splitting isogeny the labels are supported on the indicated surface spaces. Scalar multiplication transverse to an edge is injective by the product decomposition on that cover. Pullback is injective by trace. The self-Ext of each stable projectively flat type is just the exterior scalar algebra, since its endomorphism connection is flat and the only parallel endomorphisms are scalars. Distinct stable types at the same slope have zero cross Ext by the same calculation.

For \(e,f\) in different groups we have
\[
               B_f Z(k,\lambda_1)\cdots Z(k,\lambda_j) A_e=0
                           \qquad(j\ge0).                             \tag{2}
\]
First take all \(\lambda_i=\lambda\). Since the two edge directions are independent, write \(k=s+t\) with \(s\) annihilating the first and \(t\) the second. The two loop matrices commute by fact 2. Expand, move the two kinds of loops past the appropriate edges and apply (1). This proves the symmetrized identity by polarization. For arbitrary order use induction. Exchanging adjacent factors introduces a commutator as in fact 3. At least one of the two shorter strings ending at the newly inserted edge crosses groups. Its contribution vanishes by induction. Thus all orders equal their symmetrization, proving (2). Using commutators of two arbitrary spatial components here would incorrectly allow inactive edges back into the argument.

## From zero products to orthogonal subspaces

Balance the arrow representation as in [the trace proof](TRACE_BOUND.md). The full identity \(\{b,b^\natural\}=0\) holds. Evaluate it in the two color coordinates of \(k\) at this vertex. After positive normalizations and choosing orthonormal arrow labels separately for each edge and orientation, this has the form
\[
       \sum_{e\ {\rm active}}\Big(\sum A_e A_e^\dagger-
                         \sum B_e^\dagger B_e\Big)
                   +\sum_{\alpha=1}^2 [Z_\alpha,Z_\alpha^\dagger]=0 ,
                         \quad Z_\alpha=Z(k,e^\alpha).                 \tag{3}
\]
Indeed a label on a quotient surface gives its positive Hermitian norm times \((k^t u)^2\) under this evaluation with its quaternionic adjoint. The opposite order reverses the sign. In the projectively flat case take the ordinary trace over the stable type and use a common splitting cover. The Gram matrix is positive definite for each active label space since the full surface pairing with the adjoint is positive. The loop contribution follows by expanding the two paired one-forms. None of the changes of label bases affect (1) or (2).

For group \(i\) let \(W_i\) be generated by all images of its incoming matrices followed by all words in \(Z_1,Z_2\), including the empty word. Let \(P_i\) be its orthogonal projector. By (2), all outgoing matrices of other groups kill \(W_i\). Trace (3) on \(W_i\). Invariance under the two loops makes their contribution the sum of \(\|P_i Z_\alpha(1-P_i)\|^2\). Therefore
\[
       \sum_{e\in i}\sum\|A_e\|^2
          \ \le\ \sum_{e\in i}\sum\|B_e P_i\|^2
          \ \le\ \sum_{e\in i}\sum\|B_e\|^2 .
\]
Summing over the groups gives equality throughout, by the full trace of (3). Thus \(P_i A_f=0\) for every other group, \(B_e=B_e P_i\) in group \(i\), and \(P_i\) commutes with both \(k\)-loops. This proves the orthogonality of the \(W_i\)'s, including all the loop words. Every group containing a nonzero arrow has nonzero \(W_i\).

In fact **all** loop matrices reduce these spaces. For an incoming edge in group \(i\), subtract from \(s\) a multiple of \(k\) annihilating that edge, meaning choose \(c\) with \((s-ck)^t u_e=0\). Fact 1 shows that \(Z(s,\lambda)A_e\) has image in \(W_i\). Move this loop past the generating \(k\)-loops using fact 3. Every commutator preserves \(W_i\) by the edge support just proved. This proves invariance. Apply the same argument to \(b^\natural\), whose incoming matrices span the adjoints of the outgoing ones and whose \(k\)-loops span the adjoints of the previous \(k\)-loops. Its generated space for group \(i\) is contained in \(W_i\) by the reduction already proved for the two \(k\)-loops. The reverse inclusion follows by applying the same reasoning twice. Hence \(W_i\) is invariant under the adjoints of all loops too.

The conclusion concerns active edges and loops at one vertex. Inactive arrows may still couple the spaces. In particular a global invariant direct summand is not being assumed.

## Varying the inverse with fixed multiplicities

We explain why the pole estimate can be applied to these individual subspaces. A sequence of additional splitting isogenies after the inverse could change multiplicities, making it necessary to control small rank fractions. The following two Fourier transforms keep all multiplicity dimensions fixed.

Start with split lines at integral slopes \(cH\otimes S\) up to an irrelevant common twist, where \(S=2P_U-I\), \(H=\operatorname{diag}(1,-1)\), and \(c\) is a positive common integer. Clear denominators first by a **fixed** isogeny and select an irreducible factor as in [the pole proof](POLES.md). The rank proportions at all slopes are unchanged. All used slope edges remain present since deck translates span and do not change slopes. Use \(P=C_4\) and the polarization identification with the dual torus. Set \(P_*=H\otimes P\).

Twist by \(cP_*\), take a Poincare equivalence, twist the intermediate variable by \(-N P_*\) for a positive integer \(N\), then take the second Poincare equivalence with the same mixed sign. Put
\[
           t=1+\frac1{cN},\quad X_S=S+tP,\quad
           V_S=X_S^{-1},\quad d_S=\det X_S .
\]
Integrate out the intermediate variable first. Its line matrix \(-N P_*\) has index eight, and the two mixed kernels couple it to the sum of the first and last variables. The resulting projectively flat bundle has rank \(N^{16}\) and adds \(P_*/N\) in both diagonal blocks and the mixed block. The remaining source slope is \(cH\otimes X_S\), nondegenerate of index eight. Integrating out this variable gives output rank and slope
\[
       (Nc)^{16}d_S^2,\qquad
       \frac{P_*}{N}-\frac{H\otimes P V_S P}{cN^2}.                    \tag{4}
\]
For the projectively flat calculation one may split the intermediate bundle after a common multiplication and compute the relative transforms of the lines. Pullback on the source introduces a direct sum over flat kernel characters containing the desired pushforward as a summand. All resulting bundles have the same rational slope after the indicated block elimination. A summand is projectively flat as well, and Riemann-Roch gives the displayed rank downstairs. This uses the same [Fourier identities](RETURN.md) as the ordinary inverse. The common shift is even. The two equivalences preserve simplicity, all Hom and Ext products and the dimensions of the multiplicity spaces. Simple projectively flat outputs are stable. Distinct types remain distinct.

Remove the common scale, conjugation and shift in the centered curvature calculations, as in [the centered trace formula](TRACE_BOUND.md). Orthogonal conjugation by \(P\) preserves the Clifford directions up to signs. Each edge direction at \(S\) becomes \(V_Su\) up to a nonzero scalar. The identities (1) for label coefficients still hold since the equivalence transports the Ext bases. Changes of multiplicity bases for balancing do not change zero products. Thus we can use the decomposition above at every \(N\).

## The projected row equation

At the pole with spatial reflection \(S\) take a unit kernel vector \(k\) of \(X=S+P\), so \(Pk=\varepsilon k\), \(\varepsilon=\pm1\). Exactly the edges to regular neighbors are active, since
\[
                k^t V_S u=(k^t u)/(\varepsilon(t-1)).
\]
This follows also from the rank-one determinant update at \(t=1\).

For one active group, project the diagonal \(dd'h_j\) in [the sum of squares](TRACE_BOUND.md) to \(W_i\) and trace there. A loop contribution has zero trace since the projector commutes with all loops. Every active return from another group has zero projected trace, by the support on its own \(W_j\) at the vertex. This remains true when the auxiliary matrix \(h_j\) mixes the groups. For example each term with such a return has either the incoming matrix touching the projector, the outgoing matrix touching it, or the product of the two touching it after cycling. The inactive terms can be left in the sum. Each traced return has the two-form direction given by \(V_S u u^t V_S\) up to scale.

The proportion of the vertex multiplicity in \(W_i\) is at least the reciprocal of its fixed dimension of multiplicity before projection. Consequently the same Cauchy-Schwarz estimate as in (2) of [the pole argument](POLES.md) holds for this projected trace. The estimated residual is \(o(1/|d_S|)\) in the rescaled units. Multiply by \(k^t X_S\) and \(X_S\) on the two sides. The inactive returns vanish. The limit therefore gives, separately for each group,
\[
       k^t C X \ \in\
            \operatorname{span}\{(k^t u_e)u_e^t : e\text{ in group }i\},
                                                                      \tag{5}
\]
for each of the four \(C\)'s anticommuting with \(P\). Here the left side is understood as a row. Its four possible values span a four-space annihilating \(k\). Each generator on the right takes positive value on \(k\), hence at least five independent rows are required. They all lie in a five-space: if the pole flag has dimension three the regular steps are in its orthogonal five-space, and if it has dimension five the steps are inside that flag. Thus the rank has to be exactly five. The same argument on an orthogonal complement unused by every active arrow would give a zero right side. In particular no such complement of positive dimension can persist for arbitrarily large \(N\).

## A local distinction with rational flags

Use orthonormal coordinates on \(P_+,P_-\) and let \(k=e_0\), with the first four entries in \(P_+\). A rational basis of the two eigenspaces with a common length suffices. For the marked \(P\) use the sums and differences on its four exchanged coordinate pairs. Take \(L=\langle e_1,e_2\rangle,\ Z=L+\langle e_3\rangle\). The five regular extensions of \(Z\) are by \(e_0\) and the four vectors \(e_0+e_j\), \(4\le j\le7\). For each such extension vector \(x\) include \(L+\langle x\rangle\) as well. This gives a square through \(L\) for every regular neighbor. All edges are in one global square component, and the five rows at \(Z\) have rank five.

Add \(b=0,3,4\) of the upper flags \(Z+\langle e_0,e_j\rangle\) in order. The ranks of the clusters at \(Z\) are respectively
\[
                        (1,1,1,1,1),\quad(4,1),\quad(5).
\]
Only the last passes the new local test. This comparison is at \(Z\) alone. It does not give an arrow system on the example. [Check 118](receipts/118_clusters.json) builds the entire incidence graph, tests a pair of matrix models differing only by a loop, and verifies (4) by the two original block equations.
