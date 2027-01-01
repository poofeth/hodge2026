# Periodic labels and actual steps on the branches

A cyclic permutation can remove all the boundary mismatches of the **indices** while leaving most of its entries outside the degree-one Ext groups. There is also a restriction on closures supported on a proper subspace of directions. This restriction does not assume any translation rule, sparsity of the matrices or independence of the new labels.

Use [the branches](BRANCHES.md) before the common inverse. Write \(F\) for their common tensor factor, \(b_F\) for its arrow class, \(A=2I\) for the source offset and \(B=I/2\) for the terminal offset. The actual line at an index \(s\) has spatial slope \(D+\gamma I+V_s\) at offset \(D\). A step from \(B,s\) to \(A,t\) must have
\[
                       A-B+V_t-V_s                                    \tag{1}
\]
of spatial rank one, or zero in the case of a loop. The complex rank is twice the spatial rank. A flat twist cannot change that rank.

## Testing the proposed periodic replacement

Let the eight singletons range independently over \(0,\ldots,8\) with one copy per level. Keep the first unchanged and send each other level \(a\) to \(a-2\bmod9\). In this sample the offset difference is two units. The other spectators are held fixed. With indices taken modulo nine every change from \(a\) to \(b\) matches the change on translated levels. With actual slopes the diagonal entries of (1) are \(2\) in coordinate one and either zero or nine elsewhere. Each wrap contributes one extra spatial rank. There are
\[
                9\binom7j 2^j7^{7-j}
\]
indices of spatial rank \(1+j\). Of 43,046,721 inputs just 7,411,887 have an allowed closing step. On each translated coordinate there are 28 directed changes with exactly one endpoint on the admissible side of the boundary. Keeping all other translated coordinates admissible gives \(7\cdot9\cdot28\cdot7^6=207532836\) such ordered pairs. [Check 105](receipts/105_periodic.json) tests both arithmetic laws, including the zero-shift control. The nine-level sample uses the offsets of [the Wave 2r test](../../../../docs/WAVE2R_K24_86ORBIT_WITNESS_BRANCHES_BOUNDARY_AND_MUKAI_L4_CLOSURE.md), Section 1C.

More generally the terminal copy has an index \(s_*\) with \(V_t-V_{s_*}\succeq0\) for **every** index \(t\). Take the minimum level in each direction and the negative scalar end of the fan. This uses the actual tensor indexing and applies also with the large multiplicities at zero. As \(A-B\) is positive definite, all the changes (1) out of that index are positive definite. Thus no permutation of all indices, even with a different closing direction at every index, gives an actual degree-one transport. The same conclusion holds with any finite torsion labeling of the lines. Allowing the map to vanish on some indices is a different question.

## Closing in a proper subspace

Take any degree-one block \(c:F_B\to F_A\) satisfying
\[
                          b_F c+c b_F=0.                               \tag{2}
\]
This is necessary for the terminal-to-source block of **any first-order perturbation** of the whole system with square zero. The only arrows from the old terminal and into the old source are internal. In particular other first-order changes of the forward arrows do not affect this equation.

Suppose every nonloop entry of \(c\) has direction in a common proper subspace \(U\subset\mathbb R^8\). Then **\(c=0\)**.

To prove this, aggregate coefficients of each line ratio over all indices, using the rigidified additive lines. If an internal step has direction \(w\notin U\) and a nonloop step of \(c\) has direction \(v\in U\), their combined change
\[
                          D=a vv^t+b ww^t
\]
has rank two. In any other decomposition contributing to (2) at these endpoints, the direction of the closing term is in \(\operatorname{im}D\cap U=\mathbb Rv\). Its coefficient is unique, since \(\det(D-xvv^t)\) on the two-space is a nonzero constant times \(a-x\). Thus the only two terms are the two orders of the same ratios. The independent-surface product is injective as in [the step calculation](TURNS.md). The exterior sign makes the coefficient equation ordinary commutation. For every fixed nonloop ratio of \(c\), each of its aggregate matrices therefore commutes with every aggregate coefficient of \(b_F\) outside \(U\). No loop contributes to the rank-two change.

The internal coefficients outside \(U\) generate the full endomorphism algebra on each of their one-direction factors, by the matrix-unit choices in the branches. This statement uses neither the individual slope projectors nor distinct total slopes. If the fan plane is not contained in \(U\), at most one of its four directions belongs to \(U\). The remaining three still generate the full fan matrix algebra. Indeed the three diagonal commutators of [the fan proof](FAN.md) have distinct joint values at all six indices and the remaining graph is connected. [Check 105](verify_105_periodic.py) tests every deletion and rejects loss of an opposite pair. Fan labels are reserved separately from the other labels of the same ratio.

Every nonloop coefficient of \(c\) is therefore the identity on all these spectator factors tensored with a matrix on the remaining ones. In any nonzero entry \(V_t-V_s\) is supported inside \(U\). But (1) would then force the image of \(A-B\) to lie in \(U\). This contradicts its rank eight.

It remains to exclude a closing block consisting only of loops. Write it with coefficient matrices contracted against scalar functionals \(\xi\) on the antiholomorphic forms. On an internal direction \(w\), (2) requires commutation with each internal coefficient whenever \(\xi\) kills the two-dimensional form space \(L_w\), by the mixed equation in [the partition proof](TURNS.md). A loop entry between indices differing on a one-direction factor therefore lies in \(L_w\) for that factor. Two distinct changed factors force the entry into the intersection of two disjoint spaces, hence to zero. With at most one such factor changed, even a simultaneous fan change can only change \(V\) in a space of dimension at most three. It cannot cancel \(A-B\). This proves the assertion.

## Why simply adding more direct closing entries cannot work

If the only change to the forward branches is an arbitrary block \(c:F_B\to F_A\), its square on the endpoints from \(B\) to each first internal stage is the composition with the corresponding first forward step. There is just one intermediate offset index for each target, since the forward step is the identity on \(F\). For a nonloop entry of \(c\) choose one first step in a direction independent of it, possible in any of the orthonormal frames. Product injectivity forces that entry to vanish. A loop entry must lie in the form space of every first direction, again giving zero. This direct obstruction does not require a proper subspace for \(c\). The proper-subspace argument above allows simultaneous corrections to the other blocks to first order.

[The label calculation](SEPARATION.md) treats arbitrary spatial directions in that first-order problem for an open choice of the internal labels.
