# A one-form test when projected sites overlap

Here is an obstruction to changing the ranks or the arrows in a coupled product. It needs no independence of different sites. It also works when the rank after projection is smaller than the number of rows on some sites. We give it first for a direct sum of slope contributions. One common inverse or a longer sequence of axial changes is included below.

## The test on one-form assignments

Use split hyperholomorphic lines in the real symmetric chart, with slopes \(H\otimes V_s\) in the notation of [the covariance calculation](FOURTH.md). Label individual line types by \(s\), including distinct flat twists. Their multiplicities give a probability measure. Assume an irreducible solution to the square-zero equation with mean slope zero and nonzero target character. This includes an equality case of [the trace bound](TRACE_BOUND.md). A common cover splitting projectively flat factors is allowed by taking a simple constituent as in [the site proof](SITES.md).

Assign a vector \(f_s\in\mathbb R^8\) to each vertex. We say it is compatible when
\[
             f_t-f_s\in\operatorname{im}(V_t-V_s)                    \tag{1}
\]
on each actual nonloop edge. Its entries are coefficients of an antiholomorphic one-form in either one of the two elliptic groups. For a complex-rank-two step the lowest Ext space comes from the quotient surface. Multiplication by either copy of its defining spatial covector is zero there, by the index-one calculation. Thus the diagonal assignment supercommutes with the arrows. It commutes in the same sense with scalar and translation generators, and any matrix loops present give no additional condition. Closure for the differential \(d=[b,-]\) is sufficient here.

Write \(C_1,\ldots,C_5\) for \(XII,ZII,JJI,JXJ,JZJ\), and \(Q=C_5\). Equality makes each \(F(\{C,V_s\})\) exact by (5) in the trace bound. Here \(F(A)\) is the mixed two-form with matrix \(A\) and \(\{C,V\}=CV+VC\). Take the trace of its product with \(f\) in the second elliptic group. It vanishes identically, so
\[
            E[(CV_s+V_s C)_{ij} f_{s,k}]
          = E[(CV_s+V_s C)_{ik} f_{s,j}] .                          \tag{2}
\]
This argument also applies if we start with a curved solution on the rationally independent ray in [the directional test](DIRECTIONS.md), on a nonflat simple factor, in the balanced bases there.

For any array \(T_{ij,k}=T_{ji,k}\) impose (2) by replacing \(E[V_{ij}f_k]\) by \(T_{ij,k}\). The joint kernel for all five tests is
\[
 T(p)_{ij,k}=\sum_P w_P P_{ij}(Pp)_k,\qquad p\in\mathbb R^8,          \tag{3}
\]
where \(P\) runs over the 36 symmetric spatial Pauli matrices and \(w_P\) is 3 on the identity and the five axes, 1 on the others. For just the first four tests the kernel is
\[
                       T(p)_{ij,k}+Q_{ij}v_k .                       \tag{4}
\]
These are exact finite rank statements. [Verifier 73](verify_73_linear.py) substitutes the proposed bases over the integers. Modulo 1009 they have ranks 8 and 16 and the equation matrices on the 288 entries have ranks 280 and 272. This certifies both kernels in characteristic zero. Any orthogonal change of Clifford axes gives the corresponding statement with the omitted unit axis as \(Q\). Indeed products of unit axes act by conjugation on the five-space and contain the plane rotations, by anticommutation.

If \(T_{ij,k}x_k=0\) after contraction with a fixed \(x\ne0\), then \(p=0\), even in (4). To see this, the operator on symmetric matrices
\[
              B\longmapsto \sum_P w_P P\operatorname{tr}(P B)
\]
is invertible and carries the line of \(Q\) onto itself. Its value on \((xp^t+px^t)/2\) is the contraction in (3). This matrix of rank at most two before applying the operator cannot be a nonzero multiple of the invertible \(Q\). Its vanishing implies \(p=0\).

In particular if all \(f_s\) lie in one proper subspace, the five tests force \(E[V_{ij}f_k]=0\) on every entry. The same is true for an affine subspace by subtracting a constant. More generally every compatible vector assignment has a unique linear least-squares fit by a constant plus \(V_s p'\), even if arbitrary linear maps on all 36 entries are permitted. Indeed the covariance of the slope is a positive multiple of the weights in (3), so after subtracting this fit all first cross moments vanish.

## Exclusion for additive decompositions

Suppose in these coordinates the slopes are of the form
\[
             V_s=D+\sum_\alpha B_{\alpha,s}
\]
with each summand symmetric, having all its images in a fixed proper subspace that can depend on \(\alpha\). Suppose each change \(B_{\alpha,t}-B_{\alpha,s}\) has image in the step line on every actual edge. For each fixed vector \(u\) apply (1) to \(f_s=B_{\alpha,s}u\). Summing the resulting zero cross moments gives \(E[V_{ij}(V u)_k]=0\) for every \(u\), contradicting the nonzero variance.

This covers \(B_{\alpha,s}=U_\alpha^t S_{\alpha,s}U_\alpha\) for arbitrary fixed projections of rank below eight, including any number of four-coordinate sites. One-site changes suffice. Collapsed sites, coincident directions and single edges changing several terms are allowed whenever the indicated image condition holds. No assumption on products of arrows across different sites was used. For an arbitrary support one can also test the condition without site labels. Write the rank-one differences on edges as \(a_e u_e u_e^t\). Any partition into groups whose directions span proper subspaces and whose differences sum to zero separately around every graph cycle gives such a decomposition by path integration. In particular a direct sum decomposition of the spans of the edge squares forces the separate cycle sums to vanish.

## Axial changes of chart

The same conclusion holds if the decomposition is in a chart \(R_s\) obtained from \(V_s\) by a finite sequence of nonzero common scalings, shifts by \(tQ\) and inversions. Use regular charts on the chosen labels. Equivalently the total fractional change need only have invertible first row there. A chart used to test alternative coordinates need not be integral.

In fact write \(X_s=a+b V_s,\ Y_s=c+dV_s,\ R_s=Y_s X_s^{-1}\). On the first four axes one has
\[
                X_s^t\{C,R_s\}X_s=\kappa\{C,V_s\}                   \tag{5}
\]
for one nonzero scalar \(\kappa\). For a shift this follows from \(\{C,Q\}=0\), for inversion from \(V\{C,V^{-1}\}V=\{C,V\}\), and the assertion composes. These are polynomial identities after clearing denominators. Each change is symplectic up to a common multiplier. The difference of two output slopes is a multiple of \(X_t^{-t}(V_t-V_s)X_s^{-1}\). In particular ranks are unchanged.

Let \(f_s\) be compatible for \(R_s\). The assignment \(X_s^t f_s\) is compatible for \(V_s\), by the difference formula and the identity \(X_t-X_s=b(V_t-V_s)\). Every \(X_s^t u\) for constant \(u\) is likewise compatible. Thus (2) holds for \(R,f\) with positive weights multiplied by \(\det(X_s)^2\), on the first four axes. To check each exterior coefficient, complete its three indices to the top exterior word in both elliptic groups with constant one-forms in the \(R\)-chart. Pull every factor to the original chart by \(X_s^t\). This gives the determinant square on the top word. The trace is zero by (5), exactness and closure of all the pulled factors.

The mean of \(R\) for the new probabilities anticommutes with the first four axes by the same argument using only the two-form. Equivalently it is a multiple of \(Q\), also immediate from (4) with \(f\) arbitrary constant. If \(R\) has the indicated decomposition, apply (4) to its constituent columns in proper subspaces. This time all cross moments in the matrix slot lie on the line of \(Q\). The constant term does too in that slot by the mean statement. Hence every linear functional killing \(Q\) has second moment zero on \(R\). Positive weights force every \(R_s\) to be on that same line. Different such matrices have difference of rank eight, impossible for a connected nonconstant system of rank-one steps.

In this paragraph a further fixed congruence or translation in the coordinates used to **display the decomposition** is harmless. Undo it in every summand, absorbing the shift into the constant. The proof requires the image condition in those coordinates. It does not permit cancellation of arbitrary off-line changes to create an extra edge.
