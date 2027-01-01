# An uncurved system meeting all 21 columns in each simple factor

There is an actual finite choice of split hyperholomorphic lines and arrows on the marked torus with the following properties.

1. Before inversion, the empirical characters of the **21 separate groups** are exactly the 21 Gaussian characters of [the common calculation](COMMON.md). The groups are disjoint on slopes. After the common operation the total first character vanishes and the normalized character is the same polynomial in \(Z\) as in [56](receipts/56_common.json), up to common units. In particular the second coefficient is strictly positive and
   \[
                      \rho=0.7657493355916684\ldots .
   \]
   Both the input and output slope matrices have full rank at every vertex.
2. The arrows have **square zero in Ext**, including all mixed products. The endomorphisms are scalar. The directed graph of actual line types is strongly connected. Every compatible scalar assignment in either elliptic group is a constant plus a translation.
3. In every simple coefficient subquotient, every pair of different groups is joined **in both directions**. Thus no proper invariant family can be obtained by retaining only a nonempty proper subset of the 21 groups, or only a subset of slope vertices.

These statements still allow proper invariant subspaces **inside the multiplicities**. They occur here. In particular a simple subquotient need not have the character of its parent, even though it meets all 21 groups. This is a square-zero alternative to the [curved tree](ADJOINT.md). It uses a different finite realization of the same 21 columns. It need not preserve a particular list of regular stable inputs.

## The offsets and the six-line factors

Use the symmetric chart in [the return proof](RETURN.md), with \(Q=C_5\). Use \(P_v=vv^t\) on integer eight-vectors. Coordinates for integral symmetric matrices are taken in the following lattice basis,
\[
                P_{e_i},\quad P_{e_i+e_j}\quad (1\le i<j\le8)
\]
including all eight singleton coordinates. Write \(U(h)\) for the matrix with basis coordinates \(h\in[-K,K]^{36}\cap\mathbb Z^{36}\). These are the offsets. We will take \(K\) arbitrarily large.

Use the [six-line system](FAN.md) on two rows \(v,w\), pulling back by the same rows on both elliptic groups. They will be orthogonal and of the same positive length. The map is surjective and splits up to isogeny, so it is injective on Ext. In normalized units the six matrices contributed by a factor of integer scale \(k\) are
\[
           \pm 2k(P_v+P_w),\quad \pm 2k(P_v-P_w),\quad
                                \pm 2k(vw^t+wv^t).
\]
The conversion from Poincare to symmetric coordinates uses the same factor two on all matrices. The four unoriented steps have matrices \(4kP_v,4kP_w,2kP_{v+w},2kP_{v-w}\). Use these factors in a tensor product \(F\) as follows.

* Take \(m=83\) factors on \(e_1,e_2\) at scales \(3^j\), \(0\le j<m\). Write \(M=3^m\).
* Let \(D\) be the smallest power of ten strictly larger than \(M\). For each basis element, numbered \(j=0,\ldots,35\), take one further factor at scale \(D\,10^j\) with the indicated row \(v\). Take \(w=e_{i+1}\) cyclically for \(v=e_i\) and \(w=e_i-e_j\) for a sum of two coordinate vectors, using their original coordinate indices in this last formula.

Write \(V_t\) for the sum at tuple \(t\) and \(N=6^{119}\). The first \(m\) labels are distinguished by balanced ternary in the matrix entries. At each subsequent scale the difference of two distinct choices has an entry of magnitude at least twice the scale. All earlier differences have entries of smaller magnitude even when summed. Hence the \(N\) matrices \(V_t\) are distinct. The step matrices of different factors are also distinct. The odd tensor sum of the arrows has square zero. The coefficient matrices aggregated over equal line ratios generate the full matrix algebra of \(F\). Indeed they recover the separate factors with spectator identities, by their distinct steps and the last coefficient argument of the fan proof.

Use the actual input slopes, in common units,
\[
                       S(h,t)=\frac{I/2+U(h)+V_t}{p} ,              \tag{1}
\]
where \(p\) is a positive integer still to be chosen. In particular \(2pS,2p(S+Q),2p(S-Q)\) are the identity modulo two. All are invertible. So is \((S+Q)^{-1}-Q/2\), since its product on the right by \(S+Q\) is \((I-QS)/2\).

## Assigning a column to every slope

For \(B=U(h)+V_t\) use the residue of \(B_{11}/2\) modulo \(M\), dividing by two in the residue ring. This coordinate from the first \(m\) factors alone is uniform modulo \(M\) on their line labels. Indeed each balanced ternary digit has two realizations at each value. Enumerate the 210 pairs \(i<j\) of column indices starting at zero. For the pair in position \(l\), give the four residues \(4l,\ldots,4l+3\) the column assignments \(i,j,i,j\). For any fixed offset and any fixed choice of the last 36 labels, there is an edge of \(F\) joining those two columns. At least one of the two adjacent pairs avoids a carry when the first ternary digit is increased by one. Their initial residues differ by two, and only one class modulo three has a carry. The low factor has edges in both directions for each of the changes \(-1\) to 0 and 0 to 1. The other digits and labels can be held fixed on the chosen edge.

For all remaining residues, choose the column by \(B_{33}\). More precisely take an odd integer \(L>2\max_t |(V_t)_{33}|+1\). Partition the integers cyclically into intervals of length \(L\) centered at \(cL\) for integers \(c\), and assign the interval to \(c\bmod21\). In particular offsets with \(U(h)_{33}=cL\bmod 21L\) have group fractions
\[
                A_{ic}=(1-21\eta)\delta_{ic}+\eta,\qquad
                                 \eta=40/M,                         \tag{2}
\]
since each column has forty overrides. The definition uses the total slope only. It also ensures that every single offset contributes arrows between every pair of columns. All choices, including the other offsets, will have strictly positive multiplicities.

## Exact positive moment correction

Let \(\mu_i>0\) be the rational input weights of [56](receipts/56_common.json), summing to one. Let \(\mathcal G_i\) be the degree-at-most-16 moment functional on the 36 symmetric coordinates of a centered Gaussian with variances, in Pauli coefficients,
\[
       3w_i\ \text{on } I,C_1,\ldots,C_4,\qquad
       a_i w_i\ \text{on } Q,\qquad w_i\ \text{on the other 30}.
\]
These are the variances of the corresponding column. Wick's formula gives the character \(Y(a_i,w_i)\). The rationality of all moments also follows by independence and the even univariate moments. We want a rational fraction \(b_h>0\) at every offset, uniform on its \(N\) labels, satisfying
\[
 \sum_h\frac{b_h}{N}\sum_{t:\ {\rm column}(h,t)=i} f(S(h,t))
                        =\mu_i \mathcal G_i(f)                       \tag{3}
\]
for every polynomial of degree at most 16. The constant equations give the required fractions and normalization.

First ignore the vanishingly small displacements \(V_t/p\) and use (2). Inverting \(A\) gives the required moment functionals at the centers of the 21 types,
\[
         \mathcal H_i =
       \frac{\mu_i\mathcal G_i-\eta\sum_j\mu_j\mathcal G_j}{1-21\eta}.
\]
Each is strictly positive on every nonzero polynomial of degree at most 16 nonnegative on all of \(\mathbb R^{36}\). Here are effective bounds for this step.

Let \(l,u\) be the minimum and maximum ratios of the variances of column \(j\) to those of column \(i\). At a scale \(t>0\) with \(tu\le1\), the density of column \(j\) with covariance multiplied by \(t\) is bounded by \((tl)^{-18}\) times that of \(i\), by comparing determinants and quadratic exponents. Use \(t=1\) when \(u\le1\). Otherwise interpolate the expectation at 1 from the nine nodes \(t_k=(8+k)/(16u)\), \(0\le k\le8\). Indeed it is a polynomial of degree at most eight in \(t\). Drop all negative interpolation coefficients in an upper bound for a nonnegative polynomial. Let \(C_{ij}\) be the resulting bound for \(\mathcal G_j(f)/\mathcal G_i(f)\). The [fraction computation](verify_85_grid.py) checks
\[
                      1-\eta\sum_j \mu_j C_{ij}/\mu_i>0.28
\]
for every \(i\). The exponent 83 suffices for these estimates. No optimality is needed.

To justify the passage to finite rational data, use the finite-dimensional space of monomials of degree at most 16, including the constant. The closed cone generated by point evaluations has as dual precisely the nonnegative polynomials. Strict positivity on its nonzero dual puts each \(\mathcal H_i\) in the interior, by compactness of the unit sphere. Finitely many evaluations already put it in their conical interior. For example, choose a small full-dimensional simplex around it and approximate each vertex by finite positive combinations from the defining cone. The same holds after applying the invertible mixing matrix (2) to the product cone.

For each of the finitely many resulting points of type \(c\), approximate it by \((I/2+U(h))/p\) with \(U(h)_{33}=cL\bmod21L\). The basis is integral unimodular, so the approximations have error \(O(L/p)\). All offsets can be taken distinct. Choose \(p\) sufficiently large and \(K\) sufficiently large to include them. For (1) the finitely many additional displacements tend uniformly to zero. Interior persists under this perturbation, proving solvability of (3). Insert the other finitely many offsets in the box with sufficiently small positive weights. The earlier interior still allows correction to exact equality. The final linear problem is rational, so rational positive weights exist by elimination and density in the affine solution space. This is a finite existence construction. We do not enumerate the full grid or choose an effective value for \(p\).

## The arrows of the full system

At each offset take \(m_h\) copies of \(F\) with the indicated common offset twist, where \(m_h\) is proportional to \(b_h\) after clearing denominators. Use rigidified additive lines, so equal slopes are identical. This can be achieved by common multiplication. All the lines here can be taken symmetric up to torsion since the graph lines have that property. The unit change clearing (1) and the further multiplications are common to all the slopes. Ratios of either type of arrow below use the same identifications on all spectators.

Give \(h\) the source designation if \(\sum h_i=0\bmod7\), and the sink designation otherwise. Join every source to every sink when the offset difference in either sign is an integer multiple of a basis projector or one of the following extra projectors,
\[
             P_{e_i-e_j},\qquad P_{\sum_{i\in I}e_i}\quad (|I|=5).
\]
Use nonzero multiples only. Omit the finitely many lengths and directions giving a step matrix of \(F\). On each oriented offset edge assign \(m_h m_{h'}\) independent labels multiplying the individual matrix units. They exist after a common multiplication by the index-one surface calculation of [the flag arrows](ARROWS.md). Indeed the multiplicities have been fixed first, and the degree-one dimension grows as the fourth power of the multiplier. Use identities on \(F\). The new matrix \(c\) is a tensor extension of this one-sided matrix. Hence
\[
                       c^2=0,\qquad b_Fc+c b_F=0 .
\]
The second identity uses the tensor sign and holds even on coincident spatial directions. On independent directions the individual two-step products are nonzero by the product isogeny calculation in [the bridge proof](BRIDGE.md). Consequently \(b=b_F+c\) has zero square on every block.

The undirected offset graph is connected for large \(K\). In fact on every coordinate line in the box there are arbitrarily many positions of both designations uniformly as \(K\) grows. Only a bounded number of differences per point are excluded. Any two points of the same designation share a neighbor for large \(K\), and every point has a neighbor. This gives connectivity using just the basis directions.

## Three separate connectivity tests

**Line types.** At each offset the line graph is strongly connected by the fan product. For the direction of the \(j\)-th basis projector let \(q=4D\,10^j\). The two offset graphs whose centers differ by \(q\) in that coordinate have a line in common, by the chosen fan step. Moving a center by multiples of \(q\) within the box therefore stays in the same strongly connected component of line types. For every two adjacent centers along this coordinate take a common side on which both have room for twelve such steps. This is possible for sufficiently large \(K\). From either center take an even number \(0,2,\ldots,12\) of steps on that side. Since \(q\ne0\bmod7\) these choices include both designations. Choose a source from the first and a sink from the second. Their difference along this coordinate is odd, so it cannot be a step of \(F\), all of which have even matrix entries. This gives an edge in the required direction. Exchanging the designations gives the reverse connection. Thus the entire graph on line types is strongly connected.

**Scalar assignments.** Fix a fan tuple and use the offset graph. A compatible assignment has increments along any basis coordinate parallel to its vector \(v\), even on missing edges, by connectivity of the corresponding line. Mixed differences vanish since any two such vectors are independent. Thus it is a constant plus a sum of \(v h_v(t_v)\) with one univariate function per basis coordinate.

The \(e_i-e_j\) step has coordinates \(2,2,-1\) on \(i,j,ij\). The step with five ones has coordinates \(-3\) on the five singleton slots and \(1\) on their ten pairs. In either case the coordinate sum is nonzero modulo seven. For all values of the affected coordinates for which the step fits inside the box, one can arrange the required edge by tuning an unused coordinate. The unit step is never a fan difference. Compatibility projected on \(e_i+e_j\) for the first step shows that the two length-two singleton increments and the length-one pair increment are constant, by varying their three arguments independently. For the second step use a vector \(e_i-e_j\) within the five to see that the length-three singleton increments are constant. On a sufficiently long interval the length-two and length-three laws together make each singleton affine. The first step then identifies the pair coefficient with the sum of the two singleton coefficients. This proves the form \(a+U(h)v\) for one fixed tuple. The translated boxes of any two fan tuples overlap on an affine spanning set for large \(K\). Equality at the shared line types therefore forces a common constant and translation in the total slope, as in [the aligned calculation](ALIGNMENT.md).

**Coefficient spaces.** The individual fan algebras are recovered everywhere because their ratios are disjoint from the offset steps. Thus any invariant family is, in the full vector space, \(F\) tensored with a subspace of the offset multiplicities. The projections to tuples and to total line types recover each individual offset projector. The subspace consequently has the form \(\bigoplus_h W_h\). From a nonzero subspace at any source the offset arrows force every neighboring sink to be full, by the matrix-unit labels. The sum over all sinks is a proper invariant family. Taking a composition series first on the sinks and then on the quotient gives exactly the individual copies of \(F\) with the appropriate twists. Every one has all the two-way column incidences proved above. In contrast, an endomorphism must be scalar. At each offset it is an endomorphism of the multiplicities, and on every offset edge it must intertwine all rectangular matrix units. This forces a scalar on both and agreement along the connected graph.

## Inversion

Apply the common operation \(S\mapsto(S+Q)^{-1}-Q/2\) in the normalized units. Equation (3) supplies exactly the input characters used for [the full radial solve](COMMON.md), since every exterior coefficient has degree at most 16. Thus there is no approximation in the output character. All slopes can be rescaled by the same factor for the operation and its centering twist. Use the common Fourier equivalence of [the return proof](RETURN.md), and then a common multiplication cover for line splitting and the half twist.

We spell out the endomorphism issue under this last cover. Before the equivalence consider intertwiners to a fixed translate of the entire source. The internal and offset arrow systems are still distinguished by the ranks and values of their slope changes, in particular by their disjoint sets of differences. The internal systems are sums of simple copies of twisted \(F\). A translate can pair only the **same** offset, since no finite set of slope matrices equals a nontrivial translate of itself. At each offset the intertwiner is zero or a fixed isomorphism on \(F\) times a map of multiplicity spaces. For an edge the kernel on the source multiplicities propagates to the sink under every one of the matrix units. A nonzero kernel therefore makes the sink map zero. A zero sink map makes the source map zero as well, since the translated edge matrices have zero common kernel. A nonzero source map forces the sink map surjective by the spanning property of those translated matrices. Thus vanishing propagates and every nonzero global intertwiner is invertible. Translation preserves the required spanning properties by functoriality on Ext.

As in [the adjoint proof](ADJOINT.md), the endomorphism algebra on the splitting cover is then a twisted group algebra on its nonzero deck degrees. Choose a primitive summand. It has scalar endomorphisms, and its deck translates span. All such summands have the full normalized character. Every step between slope types survives on the chosen summand by the spanning and the deck action. In particular strong connectivity survives. The same is true of the compatible scalar assignment result by the first-row transformation rule of [the linear test](LINEAR.md).

The sink family is preserved by the intertwiners and remains nonzero and proper on each primitive summand. Moreover the simple subquotients after splitting are among the simple constituents of the pulled back \(F\)'s with the offset twists. Indeed the composition filtration pulls back, and these individual factors are semisimple on the cover by the deck argument for irreducibles. Every one of their simple constituents retains all its slope types and all its steps, again by deck translates. This proves the column assertion after inversion as well.

For clarity, even one sink near offset zero keeps a nonzero normalized first character after the operation. For example take \(h\) the first coordinate vector and \(p\) large. On that fiber the output slopes tend to \(Q/2\) in normalized units. Thus the construction does not permit dropping the multiplicity-space test in [the trace theorem](TRACE_BOUND.md). [Receipt 85](receipts/85_grid.json) gives the finite parameters of the fan product and the exact moment and residue checks. The unrestricted step still needed here is to mix the offset multiplicities while retaining the mixed products.
