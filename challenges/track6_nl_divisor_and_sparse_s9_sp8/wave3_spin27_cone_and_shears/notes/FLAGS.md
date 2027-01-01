# Positive finite solutions of every traced return

All nine layers admit **one simultaneous positive rational solution of both traced equations at every vertex**, in all five active directions. This includes the transition from three-spaces to four-spaces and the reverse transition on orthogonal complements. Arbitrary rational directions are allowed. One can include any prescribed finite set of rational subspaces with positive weights, including the six earlier plane classes. Their weights must be free to change. The construction adds directions beyond the two shells in [the extension test](EXTENSION.md).

More precisely, let \(P_U\) be the orthogonal projector onto \(U\subset\mathbb Q^8\). On an inclusion \(e=(U,W)\) with dimensions \(k,k+1\) put \(R_e=P_W-P_U\). There is a finite set of vertices, with \(p_U>0\) at all of them and rational five-vectors \(t_e\), such that for each \(C=C_j\)
\[
 \begin{split}
 \sum_{e\text{ out of }U} t_{e,j} R_e
      &=p_U(1-P_U)C(1-P_U),\\
 \sum_{e\text{ into }W} t_{e,j} R_e
      &=p_W P_W C P_W.                                             \tag{1}
 \end{split}
\]
The normalized character of the slopes \(H\otimes(2P_U-I)\) is the full \(F_1\) of [the inverse construction](INVERSE.md). Its first character vanishes and its second is \(Z/48\). The masses by dimension, divided by the bottom mass, are \(1,40,460,2008,3430,2008,460,40,1\). At any fixed positive integral polarization scale of the primitive lattice, one common multiple gives integral multiplicities by the [rank formula](LAYER_MASSES.md). This applies to the rational marking of \(E_8\) too.

The entries of \(t_e\) can have either sign. They play the role of traces of returning products. The argument does not produce matrices with those traces and the required products. In particular it does not assert a square in Ext. It shows that this entire system of linear equations can be met with strict positivity and the desired character.

## 1. Testing an edge from both ends

Use \(n\) for the spatial dimension in the interpolation proof. Fix two levels \(k,k+1\). A linear dependence between the equations for an edge coefficient is given by two lists of quadratic forms
\[
 B_U\text{ on }U^\perp,\qquad D_W\text{ on }W,\qquad
 B_U(v)=D_W(v)\quad (v\in W\cap U^\perp).                           \tag{2}
\]
The minus sign in a dependence is included by subtracting the upper equation. On a finite set, a right side is in the column space precisely when it pairs to zero with every such pair. This is ordinary linear algebra over \(\mathbb Q\). The entries at issue are the restrictions of the right sides to the indicated spaces.

Let \(u,w\) be nonzero volume vectors of the two subspaces in their exterior powers. Write \(z=\iota_u w\) with the sign chosen for appending the last vector. Thus \(z\) is normal to \(U\) in \(W\) and \(|z|^2=|u|^2 |w|^2\). The function \(B_U(z)=D_W(z)\) is homogeneous of degree two in each of \(u,w\) separately on the corresponding fibers. Every expression
\[
                     u_I u_J w_K w_L                               \tag{3}
\]
gives such a pair. For unit \(u\) put \(w=u\wedge v\) to get its form at \(U\). For unit \(w\) contract by \(v\) to obtain \(u\), up to sign, to get its form at \(W\). Homogeneity gives the same formulas with volume normalization for nonunit vectors. These formulas are rational on rational subspaces because only squares of normalizations occur.

We need a finite configuration on which (3) spans **all** the tests (2), simultaneously for every adjacent pair. Merely finding enough normals to span the individual matrix spaces would not show this. The next two sections give the finite construction.

## 2. Adding vertices with enough incidences on both sides

Use any rational ordered basis. Write \(N\) for the lower unitriangular group in that basis, \(E_i\) for its first \(i\) coordinate space, and consider all vertices \(g E_i\), \(g\in N(\mathbb Q)\). This is the usual open chart on each Grassmannian. We can arrange for any fixed finite list of rational subspaces to be in this chart. The necessary leading minors impose finitely many nonvanishing polynomial conditions on a change of basis, each nonempty. The inner product stays the original one.

Start with a finite list. Allow adding an \(i\)-space when already present neighbors above it give normals whose squares span the symmetric forms on its orthogonal complement, and already present neighbors below it give such a span on the space itself. A zero-dimensional test is empty. On adding this vertex, any pair of lists (2) on the enlarged set has its two new local forms uniquely determined by the old ones, in the two respective adjacent pairs. We use only uniqueness here. The existence of the extension of a particular old list is a different issue.

**A finite starting list generates the entire rational chart by this rule.** Here is a proof including the treatment of the ends of a finite sample.

For \(g\in N(\mathbb R)\) use
\[
 D(g)=\max_{a>b} |g_{ab}|^{1/(a-b)},\qquad
 (\delta_r g)_{ab}= r^{a-b}g_{ab}\quad(a>b).
\]
The dilations are group automorphisms. The simple moves \(X_j(t)=I+t e_{j+1,j}\) generate \(N\). In fact a general elementary move is a nested commutator, using
\([I+t e_{a,a-1},I+e_{a-1,b}]=I+t e_{a,b}\) for \(a\ge b+2\).
Column elimination in a fixed order and these words express the inverse of every \(g\) with \(D(g)=1\) as a word of bounded length with bounded real parameters. The bounds are uniform by compactness, since the parameters can be chosen polynomially before the substitutions into the commutators.

Include all \(g E_i\) for \(g\in N(\mathbb Z)\) of \(D(g)\le R_0\), where \(R_0\) will be a sufficiently large finite constant. Include the bottom and top. Close by the rule, meaning take the union over all finite numbers of applications. Suppose \(g E_i\) is missing with integral \(g\) and with \(R=D(g)\) minimal. Such a minimum exists because the bounded sets of integral matrices are finite. At least one side, above or below, fails the span test. Thus on that side a nonzero quadratic form vanishes on all the normals to already included neighbors.

We can make a planned right move \(X_j(t)\) at a missing vertex whenever \(j\ne i\), rounding \(t\) to the nearest integer. It preserves the vertex. Now move to a missing neighbor on the failing side. For the upper side, multiply the new matrix on the right by
\[
                I+\sum_{a>i+1} z_a e_{a,i+1}.
\]
This keeps its first \(i\)-space and varies the next vector over an affine chart of the quotient. The failing quadratic restricted to that chart is nonzero. Thus some choice \(z_a\in\{0,1,2\}\) avoids its zeros, by interpolation of degree two. The new \((i+1)\)-space is missing. For the lower side use
\(I+\sum_{b<i} z_b e_{i,b}\) instead. The hyperplane normal in the \(i\)-space then varies over an affine chart in dual coordinates, giving the same conclusion. In both cases the metric identification is linear and invertible on the quotient or its dual. For an empty set of parameters the same argument uses a nonzero constant.

If \(j=i\), first take a missing neighbor by this procedure with no planned move. The new dimension differs from \(j\), so the move is now possible. The bottom and top are present, so the procedure could never be forced onto a missing endpoint of those dimensions.

Apply this strategy to the word for \((\delta_{1/R}g)^{-1}\), multiplying every simple parameter by \(R\) before rounding. There is at most one extra waiting move per letter. After dilation back by \(1/R\) the rounding errors are at most \(1/(2R)\), and each extra triangular factor tends uniformly to the identity. There are boundedly many factors, with all normalized entries bounded. Therefore the normalized final matrix tends uniformly to the identity. We can choose \(R_0\) so its \(D\) is less than \(1/2\) whenever \(R>R_0\). This contradicts minimality of the missing integral representative. This proof also gives a finite choice of \(R_0\) by bounding the coefficients of the resulting finitely many polynomial products.

To pass from integers to rationals, suppose all \(g w E_i\) are included for integral \(g\), for all \(i\), with a fixed \(w\in N(\mathbb Q)\). This starts with \(w=I\). Replace \(w\) by \(w'=w X_j(t)\) with \(t\) rational. Only dimension \(j\) changes. For either of the two neighbor families just used at \(g w' E_j\), take parameters that are multiples of a common positive denominator such that \(w' h (w')^{-1}\) is integral for the varying triangular factor \(h\). Those neighbors are already included, since
\[
                g w' h E_{j\pm1}
                 =g(w'h(w')^{-1})w E_{j\pm1}.
\]
Their normals give both spans by three-point interpolation on each coordinate. The new \(j\)-space can be added. Rational simple generators now give the whole chart.

## 3. Identifying the global tests and stopping after finitely many additions

Fix \(k\). The space of pairs (2) on the whole rational chart is finite-dimensional, since it injects into the forms at the finite starting list above. Evaluate them on the flags of \(g\in N(\mathbb Q)\), using the exterior products of its actual initial columns in dimensions \(k,k+1\). Write the resulting functions as \(f(g)\). Every nested pair in the charts occurs this way. Indeed normalize the first \(k\) coordinates of the smaller subspace to an identity block, then take the additional vector in the larger subspace with first \(k\) entries zero and next entry one. Evaluation is injective by variation of the normal over an open chart at either end.

The space of functions is stable under left translations by \(N(\mathbb Q)\). To see this even in a nonorthogonal basis, the property used is homogeneous quadratic dependence in \(w\) with \(u\) fixed and in \(u\) with \(w\) fixed. An invertible linear map carries each of these linear fibers to another. Conversely those two homogeneities with the quadratic formulas recover (2), using \(u\wedge v\) and contraction as above. Consequently we have a finite-dimensional rational representation.

Its matrices on any rational one-parameter elementary subgroup are polynomial in the parameter. Here are details excluding any regularity assumption on the original lists. For a given matrix on this subgroup and an eigenvalue \(\alpha\), there are \(m\)-th roots \(\beta\) for every \(m\) whose algebraic degrees are bounded by the representation dimension, by taking the matrix at \(1/m\) times the parameter. Take a positive integer \(d\) such that \(d\alpha\) is an algebraic integer. Then \(d\beta\) is integral and all its conjugates are bounded independently of \(m\). The coefficients of its minimal polynomial are bounded integers of bounded degree. Only finitely many such \(\beta\) occur, so \(\alpha\) is a root of unity. Roots of unity of bounded degree also form a finite set by the same coefficient argument. Taking a common power and using divisibility of the parameter group proves that every matrix on this subgroup is unipotent. Its finite logarithm is additive, hence rational-linear in the parameter. Exponentiating gives the claim. Factorization into elementary moves now gives polynomial dependence of \(f(g)\) on all entries.

For an arbitrary column matrix \(G\) in the big cell write \(G=g b\) with \(b\) upper triangular. With \(\Delta_i\) the leading \(i\)-minor, put
\[
             H(G)=\Delta_k(G)^2\Delta_{k+1}(G)^2 f(g),\qquad
             \Delta_0=1 .
\]
This is the value on its actual two volume vectors. The only possible denominators are leading minors of orders \(1\) through \(n-1\), by triangular elimination. Along \(G X_i(t)\) only the \(i\)-th initial subspace can change. Its volume vector varies affinely. Consequently \(H\) is a polynomial of degree at most two there, and constant if \(i\) is neither level. This holds for all rational points where the initial factorization exists and hence as a rational identity in \(t\). For generic \(G\), this line crosses the divisor \(\Delta_i=0\) simply with all other leading minors nonzero. Such crossings are dense in that divisor. At a generic point of it the minor with column \(i\) replaced by \(i+1\) is nonzero, so moving back along the same line reaches the big cell. Leading determinants are irreducible, for instance by the irreducible rank factorization of the singular matrices. Thus no supposed leading-minor denominator can remain.

Finally, the polynomials with this right triangular transformation law are spanned by (3). For a short verification, their space and the span of (3) are stable under left row operations. Use the monomial inner product with squared norm the product of factorials of the exponents. The infinitesimal row operations have as adjoints the opposite operations, so the orthogonal complement of the proposed span within the space is also stable. If nonzero, take a nonzero row-weight vector in that complement with lexicographically largest row degrees. Adding an earlier row to a later one must fix it, since the derivative would increase that weight. Such a lower-unitriangular invariant is determined on \(G=g b\) by its value at the identity, hence is a multiple of \(\Delta_k^2\Delta_{k+1}^2\), already in the span. This proves the assertion. If the initial basis was nonorthogonal, changing back only takes linear combinations of exterior coordinates.

Enumerate finite additions as in Section 2, so every rational vertex is eventually included, with all its incidences to earlier ones. This is possible by enumerating the countable chart and appending finite derivations. For each adjacent pair the allowable lists on a larger finite set inject into those on the starting list by uniqueness. The images are nested subspaces of a finite-dimensional space. Once all drops in dimension have taken place, every remaining list has unique consistent extensions to all subsequent stages. Thus it is global. Taking a common finite stage for all adjacent pairs proves the required finite claim. This can also be found by checking when the ranks of (3) and the dimensions of (2) agree. The starting set may include any specified finite rational list in the chart.

## 4. Why the full character passes every test

Return to \(n=8\). For a symmetric \(S\), the character of \(H\otimes S\) gives all products of two minors of \(S\), with signs, using the opposite elliptic blocks. Equivalently it gives the tensor square of the maximal wedge of
\[
                     \frac12\binom{I+S}{I-S}.
\]
Indeed this is just an invertible row change on the stack \(\binom S I\). For a reflection \(S=2P_U-I\), the stack is the pair of complementary projections. With the bottom exterior indices identified by the Hodge star, the wedge has only its level \(k=\dim U\) component. That component is \(u\otimes u\) for a unit volume vector \(u\). For example, complete \(u\) to an oriented orthonormal basis before taking the wedge. Thus the full character determines the **separate fourth volume moments**
\[
                       M_k=\sum_{\dim U=k}p_U\,u^{\otimes4}.
\]
Conversely they determine the character. Their entries are rational for rational masses on rational spaces.

For \(C=C_j\), write \(D=h_C\). The identity
\((L_D-\Lambda_D)F_1=0\) from [the rotation calculation](INVERSE.md) holds for each of the five Clifford forms. The calculation there picks one of the ten forms in \(Z\), and applies to each of these five. On the stack this infinitesimal operation is
\[
                          \begin{pmatrix}0&C\\-C&0\end{pmatrix}.      \tag{4}
\]
In fact at \(e^{h_S}\), the mass derivative is \(-2\operatorname{tr}(CS)\) and the slope derivative is \(C+SCS\), by contraction of the exponential. Acting on \(\binom S I\) gives \(\binom{S+tC}{I-tCS}\) to first order. Factoring the lower block gives precisely these two derivatives, since the determinant occurs twice. The row change above commutes with (4).

Let \(E_x\) mean appending \(x\) by exterior multiplication. From level \(k\) to \(k+1\) the action on a single wedge is
\[
          A_C=\sum_{a,b} C_{ab} E_{e_a}\otimes E_{e_b}.
\]
The reverse move is \(-A_C^t\). One sees this by moving one row index from the bottom block to the top and using the complement sign. The sign and each coefficient on all 12,870 basis wedges for each \(C_j\) are also checked in [31](receipts/31_flags.json). With \(q_k=u\otimes u\), use \(M_k\) as a matrix \(\sum p_U q_k q_k^t\). The \((k+1,k)\) block of the derivative of the tensor square gives
\[
                           A_C M_k=M_{k+1} A_C .                       \tag{5}
\]
Its \(K,L\) row and \(I,J\) column say exactly that the two right sides of (1) have the same pairing against the test (3). For the lower side, use \(u_Iu_J (u\wedge v)_K(u\wedge v)_L\) paired with \(C\). Appending kills the component of \(v\) in \(U\). For the upper side use \(w_Kw_L(\iota_v w)_I(\iota_v w)_J\). Contraction kills the component outside \(W\). This proves compatibility at every adjacent pair using just the prescribed moments.

## 5. Strict positivity after including all needed vertices

The [inverse construction](INVERSE.md), after dividing its spatial slopes by \(2a\), gives a finite positive rational law on reflections with normalized character \(F_1\). We show that at each level the fourth powers of its unit volume vectors span the space of such powers for **all** real subspaces of that dimension. This is stronger than positive definiteness of the Gram on quadratics.

Use the notation \(P=C_4\). Write a symmetric matrix anticommuting with \(P\) as
\[
                      R=\begin{pmatrix}0&B^t\\ B&0\end{pmatrix}
\]
on \(P^+\oplus P^-\). Before the final inverse, the invertible corners of [the critical transform](SIX.md) have this form. [Verifier 32](verify_32_interior.py) selects 17 of them that are affinely independent in the 16 entries of \(B\). In orthogonal bases of equal length the determinant with a leading column of ones is 65,536. It also checks two corank-one corners, one with kernel in each \(P\)-eigenspace. Each has a nonzero complementary minor and the quaternionic translates of its kernel vector span that entire four-space. The [receipt](receipts/32_interior.json) gives indices in the integer corner table starting at zero.

In the positive sum of [the correction](BALANCE.md) fix one node, one count and one twist. There are more than 20 independent triples. Use the unrotated type of triple with positive weight, and choose the identity color in at least 16 triples. Both this type and this color have strictly positive probability. In each of those 16 triples, vary one factor among the 17 invertible choices, leaving the other two fixed and invertible. This adds to the resulting \(B\) an affine image of every integer point
\[
                      r_i\ge0,\quad \sum_{i=1}^{16}r_i\le16
\]
by an invertible linear part. Indeed \(r_i\) counts replacements of the reference choice by choice \(i\), with a common nonzero scale. These points interpolate all polynomials of total degree at most 16. The products \(\prod_i\binom{r_i}{a_i}\) for \(\sum a_i\le16\) give a triangular evaluation matrix with diagonal one.

For \(k\le4\), put \(c=4-k\). In \(c\) further triples choose a corank-one factor whose kernel is in \(P^+\), keeping the other two invertible. Vary the color of each such triple independently over the [positive quaternion rule](receipts/29_cubature.json). If the normals \(n_1,\ldots,n_c\) are independent, the support is transverse with spatial part
\[
              V=A\oplus P^-,\qquad A=P^+\cap\langle n_i\rangle^\perp .
\]
It occurs with positive weight. Independence gives surjectivity onto the product of the normal quotients on the tori, so the intersection is nonempty for every translation. Its slope is the restriction of the sum, with any singular-corner term defined on its support. The finite sums still give the affine interpolation family on \(A\), since arbitrary fixed terms on \(A\) extend to a map on \(P^+\). All other triples may be fixed invertible.

At the inverse transform the normalized output is \(-P-2(R-P)^{-1}\) on \(V\), and \(-P\) on \(V^\perp\). Its positive eigenspace is the graph of \(x\mapsto-Bx\) on \(A\), as is seen by multiplying the eigenvalue equation by \(R-P\). For \(k\ge4\), use \(c=k-4\) normals in \(P^-\) instead. Its negative eigenspace is the graph \(y\mapsto B^t y\) over the remaining \((8-k)\)-space in \(P^-\), and we take the orthogonal complement.

Suppose a quartic on exterior coordinates vanishes on this level of the finite law. Use unnormalized volumes. For fixed independent normals the graph formula has exterior degree at most \(\min(k,8-k)\) in \(B\), so interpolation makes the quartic vanish for **every** \(B\). We may now vary the normals independently. Before the graph map, a volume for their orthogonal complement in the chosen four-space is \(*(n_1\wedge\cdots\wedge n_c)\). The graph volume is linear in each normal. Dependent normals give zero automatically. The square of the quartic has degree at most eight in each normal and is nonnegative. The quaternion rule is exact through degree 16 and each unit quaternion orbit of a nonzero vector fills its sphere in that four-space. Integrate successively to see that the quartic vanishes for all real choices of normals. Conjugating by a color changes some of the fixed terms, but interpolation in \(B\) was performed for each tuple first. The resulting graphs fill an open dense chart, which proves the span assertion at every level.

Include this original finite list and any desired extra vertices in the starting list of Section 2. Choose the enlarged finite configuration of Section 3. Assign small positive rational masses to its added vertices. At each layer express their added fourth moment as a rational linear combination of the old ones using the span just proved. Subtract the coefficients from the original masses. Taking a sufficiently small common multiplier leaves all masses strictly positive. These operations preserve \(M_k\), including the total mass by contraction. Thus (5) holds. Now (2) and (3) prove solvability of (1) over \(\mathbb Q\). This completes the construction.

## 6. Size, checks and what is still missing

There is also a terminating search prescription. Start with the original finite list, enlarge as in Section 2, and at each finite stage check for the span in Section 3 by rational elimination. After success, the last paragraph gives positive weights and one solves the linear systems for the edges. No cutoff on the lengths of primitive vectors enters.

The existence proof does not require executing that very large search. [Verifier 31](verify_31_flags.py) tests a complete finite example for \(n=3,k=1\). Use lines \((1,b,d)\) and planes with covectors \((-c,-a,1)\), with \(|a|,|b|\le4\), \(|c|,|d|\le7\). The flags have \(d=c+ab\). On their 819 incidences the 810 coefficients of the two lists have 783 independent equations modulo 1009. The products (3) restrict with rank 27 modulo the same prime. Since these products give actual quadratic lists on the two fibers, the two rank lower bounds add to 810. This certifies completeness over the rationals. With height six instead, the number of rows alone leaves at least 37 degrees of freedom. The reader also checks the triangular generators and the degree-two interpolation ranks through dimension eight.

The proof resolves the simultaneous linear problem in the unrestricted rational marking. Passing to actual arrows requires, among other conditions, cancellation of the products at distinct endpoints and matrix identities before taking trace. The construction does not assume that the primitive arrows in [the conormal model](CONORMAL.md) have these properties.
