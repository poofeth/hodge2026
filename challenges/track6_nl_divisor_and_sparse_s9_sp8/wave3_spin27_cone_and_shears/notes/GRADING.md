# A graded criterion for the curved square

There is a second way to look for an equality case. It suffices to solve a **one-sided square-zero equation with a strict weight inequality**. This criterion allows nontrivial vertex multiplicities. It also gives two obstructions, one from sums of first Chern classes and another from the number of grades needed by a reflection system.

## Statement

Use the Ext algebra, trace, \(\Lambda,\natural\) and central \(o_j\) of [the trace proof](TRACE_BOUND.md). Let \(A=\sum a_j g_j\) with real \(a_j\), and choose the real Chern normalization \(o_A^\natural=o_A\). Put
\[
     \theta_i(A)=\operatorname{tr}_{D_i}\Lambda o_A(D_i),\qquad
     \theta(W)=\sum_i\theta_i(A)\dim W_i .
\]
On the indicated multiplicity system suppose \(o_A\) has trace zero and \(\mathcal Q(o_A)=0\). These assumptions hold for every \(A\) when \(c_1=0,\ \operatorname{ch}_2=aZ\), by the twice-applied trace identity. In this note a coefficient representation \(f\) is *stable for the weights* if \(\theta(V)=0\) and \(\theta(W)>0\) for every nonzero proper invariant family. The sign is chosen so that a sink should have positive weight.

* Given \(f^2=0\) stable for the weights, one obtains an irreducible solution \(b^2=-o_A\) on the same spaces. The representation \(f\) need not be simple. If the character is the desired nonzero one, it is enough to exhibit \(f\) for just one real direction. Strict stability persists under small variations. One can choose a nearby rational direction and use the [return to the Gaussian torus](RETURN.md). In general for this return use \(A^2=-|a|^2I\) and the same graph argument as for 50 there.
* Conversely, if the curved equation is soluble, choose a nonzero subdimension vector minimal among the ones on which it is soluble. On that system there is a weight-stable \(f\) with \(f^2=0\) **raising an integer grading by one**. For this direction of the criterion the trace and \(\mathcal Q\) conditions on the minimal vector follow from solubility itself. One may restrict the arrow spaces to any fixed linear subspaces stable under multiplicity changes and quaternionic conjugation, for instance a prescribed set of undirected edges and no loops.

In particular an irreducible square-zero equality case, or a solution on the dense direction of [the single-ray argument](DIRECTIONS.md), requires such a graded representation for a generic real direction. Indeed independent variation there gives a nonempty Zariski open set of directions. Choose real rationally independent entries in that set. Each simple factor on these entries is horizontal, so the hypothesis on the second character is inherited. Take a nonflat factor when the original second character is nonzero. A minimal subdimension vector may be taken with nonflat support, first dropping flat-only factors. In the reflection case no slope is flat.

## Weight stability supplies the whole square

For a weight-stable \(f\), change multiplicity bases so that
\[
                         \Lambda\{f,f^\natural\}=\Lambda o_A.         \tag{1}
\]
Here \(\{\ ,\ \}\) denotes the sum of the two products. The finite-dimensional argument is included to specify the sign and the treatment of ranks. Minimize
\[
              \|g f g^{-1}\|^2-2\sum_i\theta_i(A)\log|\det g_i|
\]
modulo a common scalar. Use singular value decompositions with logarithms \(\lambda_1\le\cdots\le\lambda_n\) of all the singular values in one ordered list, recording their vertex labels. Normalize their sum to zero. If their range tends to infinity on a sublevel set, pass to a subsequence with fixed ordering and convergent unitary factors. Divide the logarithms by their range and pass to a limit. Every cut at a positive limiting gap has its lower part invariant in the limiting unitary bases. Indeed a nonzero entry across the gap would cost exponentially more than the linear determinant term. Each such proper lower part has positive total weight. By summation by parts the negative determinant term divided by range tends to twice the sum of the limiting gaps times the corresponding lower weights. This is strictly positive, a contradiction. Existence and differentiation in Hermitian directions give (1).

Set \(B=\{f,f^\natural\}\). It is real. Graded cyclicity, \(f^2=0\) and \((f^\natural)^2=0\) give \(\nu_2(B^2)=0\). Also \(\nu_2(Bo_A)=0\) by centrality. Consequently \(B-o_A\) is primitive by (1) and has zero primitive norm. Thus
\[
                 B=o_A,\qquad b=f-f^\natural,\qquad b^2=-o_A.
\]
Moreover \(b^\natural=f^\natural+f\) and \(\{b,b^\natural\}=0\). Any invariant family of \(b\) therefore splits orthogonally. In fact tracing the contracted last identity on that family gives the sum of the squared norms of all entries into it from its complement, with no outgoing contribution. Thus both \(b,b^\natural\) preserve the family, and so does \(f\). The trace of \(b^2\) on the family is zero, forcing weight zero and excluding a nontrivial family. This proves irreducibility.

## Minimization supplies a grading

On a minimal vector every solution of the curved equation is irreducible. An invariant subspace would give a smaller solution by the diagonal block of the square. Take a minimum of \(\|b\|^2\) on the entire closed set of solutions there. This minimum includes changes of multiplicity bases and has the balancing properties in [the trace proof](TRACE_BOUND.md). Indeed \(\operatorname{tr}(b^2)=0\) by cyclicity, and \(\nu_2((b^2)^2)=0\) by the same sign. As \(b^2\) is real, \(\mathcal Q(b^2)=0\).

Write \(b'=b^\natural,\ d=[b,-],\ d'=[b',-]\) with graded brackets. We have \((b')^2=-b^2,\ \{b,b'\}=0\). By equation (5) of the trace proof there exists a Hermitian \(h\) on the multiplicity spaces with
\[
                           dd'h=b^2 .
\]
Hermitian symmetry follows by taking the traceless solution and conjugating. Set \(x=b-2d'h\). Then \(dx=d'x=0\). Further \(x^2\) is \(d'\)-exact, since \(x\) represents \(b\) modulo \(d'\)-boundaries and \(b^2=-d'b'/2\).

It matters that \(x\) is the tangent of actual solutions. In the formal equation for \(b+t x+\sum_{k\ge2}t^k x_k\), choose all \(x_k\) for \(k\ge2\) in the image of \(d'\) on degree zero. At each order the curvature error is \(d\)-closed by the graded Bianchi identity. It is \(d'\)-exact by the preceding square calculation, since all further terms are \(d'\)-boundaries and \(d,d'\) anticommute. The elementary \(dd'\) argument of [the direction proof](DIRECTIONS.md) kills it by choosing the next \(x_k=d'u_k\). This is a formal solution on the same allowed spaces. [Analytic Artin approximation](https://arxiv.org/abs/1506.04717) on the finite polynomial equations gives a convergent solution agreeing through first order.

Now \(x\) is perpendicular to \(d'h\), since \(d'x^\natural=0\) and the first-degree pairing is the cyclic trace against \(x^\natural\). The derivative of the squared norm in this tangent is \(2\|x\|^2\), hence \(x=0\) by minimality. With \(K=-2h\) this gives
\[
                  [K,b']=b,\qquad [K,b]=b',\qquad
                  f=(b+b')/2,\qquad [K,f]=f .
\]
Thus \(f^2=0,\ b=f-f^\natural,\ \{f,f^\natural\}=o_A\). The eigenvalues of \(K\) lie in a single coset of \(\mathbb Z\) by irreducibility, and we shift them to integers. For an \(f\)-invariant family the trace of (1) on it equals the sum of squared norms of entries from the complement into the family. If zero, both \(f,f^\natural\) preserve it, so it is zero or full by irreducibility of \(b\). This proves the criterion.

## What a wall would require

Suppose the full character is the desired one, so (1) can be used for every real direction in the open cone where \(f\) stays weight-stable. This is a polyhedral cone since there are finitely many possible subdimension vectors. For an invariant family \(W\), let \(M_W\) be the Hermitian matrix of its total first character. At every interior point the trace on \(W\) of the **uncontracted** identity \(\{f,f^\natural\}=o_A\) is positive semidefinite as a quaternionic Hermitian form. Indeed only the incoming entries survive under trace. For a one-form \(\eta\), the form \(\eta\eta^\natural\) represents a positive multiple of its quaternionic rank-one projector. Take the sum on matrix entries and the spatial average for the cohomological trace. The same semidefiniteness holds at the boundary by continuity, since the left side after tracing is determined by \(M_W,A\).

At a facet where \(\theta(W)=0\), this form has zero trace, so vanishes. Thus \(N_{g(a)}c_1(W)=0\) throughout the linear span of the facet. Write \(\nu\) for a real unit normal. In the first marking put \(M_W=iS_W\) with \(S_W\) quaternionic skew-Hermitian. The vanishing condition says that \(S_W\) anticommutes with all six Clifford directions perpendicular to \(\nu\). Consequently
\[
                            M_W=c\,i g(\nu)
\]
with \(c\ne0\) real. To see this, multiply by \(g(\nu)\) to get an operator commuting with those six generators. Their 64 spatial products form a basis of real eight by eight matrices, by the Clifford signs or the [integer check](../verify_19_grading.py). Rotating the normal preserves the assertion. The quaternionic commutant is only the color quaternions. It commutes with \(g(\nu)\), and skew-Hermitian symmetry of \(S_W\) forces the color multiplier to be real. The nonzero weight functional excludes \(c=0\). Thus every facet requires a first-character sum of full complex rank 16 on an exact Clifford direction. In the symmetric chart with first characters \(H\otimes S_i\) the sum must be a multiple of \(H\otimes C(\nu)\) for an active normal. This is a restriction on actual invariant families of the one-sided system.

## A width bound independent of the loops

Consider the reflection slopes \(H\otimes(2P_U-I)\) of [the layer calculation](LAYER_MASSES.md). Choose the common sign of the real direction so the spatial matrix representing \(o_A\), up to a positive constant, is
\[
       L_U=P_U C P_U-(1-P_U)C(1-P_U),\qquad C=\sum_{j=1}^5 a_j C_j.
\]
Take the coefficients real and generic. Every restriction \(C|_U\) to a subspace in the finite list is nonsingular, including restrictions to complements. Indeed at a maximum-rank member of a symmetric pencil of deficient rank, every member has zero quadratic form on its kernel. This follows by bordering an invertible block by one kernel vector and differentiating its determinant. Here that would give \(v^t C_j v=0\) for every \(j\) on a nonzero real vector, impossible by the Hopf norm identity.

Write \(\sigma(U)\) for the positive index minus the negative index of \(C|_U\). In a consecutive inclusion it changes by exactly one. The indices of \(L_U\) are
\[
                       (4+\sigma(U),\,4-\sigma(U)).
\]
In fact \(C\) has indices \((4,4)\), and the Schur complement of its restriction to \(U\) has inverse \(C|_{U^\perp}/|a|^2\). This also gives the claimed indices by subtraction.

Let the smallest and largest grades be \(l,h\). A nonzero vector at grade \(h\) has no outgoing arrow, so its moment is positive semidefinite, giving \(\sigma=4\). At grade \(l\) one gets \(\sigma=-4\). For any occupied grade \(j\) at \(U\) with \(\sigma(U)<4\), a negative direction in its moment requires some outgoing arrow at grade \(j+1\), possibly a loop. Continue until reaching signature 4. Since every step changes \(\sigma\) by at most one, \(h-j\ge4-\sigma(U)\). Reversing the argument for incoming arrows gives
\[
             l+4+\sigma(U)\ \le j\ \le h-4+\sigma(U).
\]
Thus the width is at least eight. At width eight every vertex is concentrated at its signature grade up to one shift, so there are no matrix loops. In the [primitive conormal model](CONORMAL.md) this case is impossible by the loopless exclusion. Any solution there using arbitrary matrix loops would need width at least nine and hence at least ten occupied levels. This is a restriction on the graded solution guaranteed by minimization. It is not a claim that every initial arrow matrix is already graded.

## A check on the four-dimensional example

Replace the spatial dimension eight by four and take \(C=3XI+4ZI+5JJ\). In this instance the same index argument gives width at least four. [Verifier 16](../verify_16_pair.py) regrades the rank-448 example by the signatures, taking just the raising entries of its 50 by 50 matrix. This has square zero since it is the grade-two part of a central square. The width is four. The [graded entry in the receipt](../receipts/16_pair.json) also verifies weight stability by a positive flow.

For an inclusion \(i\subset j\) let \(R_j\) be the bundle rank per copy at \(j\), \(d_i,d_j\) the lattice Gram determinants, and \(B\) the coefficient matrix multiplied by 60. The signed weight from \(i\) to \(j\) is
\[
                  R_j(d_i/d_j)\operatorname{tr}(B_{ji}B_{ij}) .
\]
Each sign agrees with the increase of signature. After orienting by increasing signature, all 144 weights are positive. Incoming minus outgoing at each vertex is \(60^2\) times its total rank times \(\operatorname{tr}(T_U C)/2\), proportional to the prescribed weight by the returning products. For ordinary one-dimensional vertices, selecting a closed set therefore leaves only positive incoming contributions. The two endpoints have weight zero and are two-dimensional. If the invariant space there is a line, charge it for all incident incoming arrows whose image lies on that line. The forced outgoing weight to selected vertices exceeds this charge. Indeed the verifier tests the six possible incoming image lines at each end. Other lines receive no charge and cannot be killed by all outgoing rows. For a zero or full endpoint subspace use the ordinary cut. Adding these inequalities proves strict positivity except for an empty or full family by connectivity. This verifies the width and sign conventions on a nontrivial soluble case.
