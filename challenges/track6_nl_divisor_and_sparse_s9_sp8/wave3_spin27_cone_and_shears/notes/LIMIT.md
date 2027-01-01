# More than 97.72217513 percent with finite quivers

There are finite irreducible square-zero systems of lines on the marked sixteenfold whose squared projection fractions approach
\[
 \boxed{\displaystyle\frac{68437+351\sqrt{249}}{75700}
              =0.9772217513495\ldots .}
\]
In particular some finite systems strictly exceed \(9772217513/10^{10}\). The fraction is for the averaged character. This is a limit construction, without an effective rank estimate for this threshold. It leaves a positive gap and makes no claim of optimality.

The starting factors can be just four-cycles. What changes is the order of operations. After taking products in more than eight spatial dimensions, we mix the graph coordinates and then pull back to eight spatial dimensions. The common invertible changes in [the relation obstruction](RELATIONS.md) do not include that last step.

## A family of finite systems

A law below is a finite list of real symmetric eight by eight matrices with probability weights. Its mean is subtracted. The weights record ranks including multiplicities. For a real symmetric \(n\) by \(n\) matrix \(K\) with nonzero principal minors and a real eight by \(n\) matrix \(V\), use
\[
 d_I=\det K_{II},\quad H_I=\operatorname{pad}(K_{II}^{-1}),\quad
 p_I=\frac{d_I^2}{\sum_J d_J^2},\quad S_I=V H_I V^t,\qquad I\subset[1,n].
                                                                    \tag{1}
\]
Take \(d_\varnothing=1,\ H_\varnothing=0\). The associated slopes are \(H\otimes(S_I-\mathbb E S)\) with \(H=\operatorname{diag}(1,-1)\), up to common scaling.

**Realization lemma.** Every law (1) is approached arbitrarily closely, vertex by vertex and up to overall positive scale, by actual finite irreducible square-zero systems of lines with zero first character. All nonzero arrows change the slope by complex rank two. Here and below approximation means convergence of the finite numerical data. No limit bundle is used.

To see this, use \(n\) factors of the graph pair \(y=0,2x\) of [the cube](CUBE.md), this time with multiplicities one and one. Use distinct intersection labels in the two directions and no loops. The odd sum has square zero and is irreducible by the same tensor argument. Put \(K=I_n+2B/d\) first, where \(B\) is symmetric integral and \(d\) is a positive odd integer. These choices are dense and their principal minors are nonzero by reduction modulo two. Push forward by the isogeny
\[
                  f(x,y)=(d x+B y,y).
\]
Then apply the relative Poincare equivalence in the second factor. On graph \(I\) the projection matrix is \(d I_n+2B D_I\), where \(D_I\) selects \(I\). As in the cube calculation, the result is a projectively flat bundle of rank \(d^{2n}d_I^2\) and slope \(X\otimes(2H_I/d)\). Its projective flatness follows directly from pulling the pushforward of the Poincare line back along this projection. It need not be simple.

Here is the irreducibility check for the extra pushforward. An invariant proper nonzero family after the equivalence would give a degree-zero idempotent \(e\ne0,1\) with \((1-e)b e=0\). Transport it back and pull back by \(f\). The resulting operator acts on the direct sum of the deck translates of the original graph system. Degree-zero maps between distinct translated graph types vanish, since the structure sheaves are pure of the same dimension with different irreducible supports. Maps of any type to itself are scalars before multiplicities. Thus the idempotent cuts out an ordinary subrepresentation of the coefficient matrices, with the vertex labels taken over the union of the supports. Each translate is simple as a coefficient representation. They are pairwise nonisomorphic. Indeed different bits determine different graph directions, so an isomorphism must preserve every translated graph support. A deck difference is \((a,0)\) with \(da=0\). Preserving the all-one graph requires \(2a=0\), hence \(a=0\). A submodule of a sum of pairwise inequivalent simples is the sum of a subset. The deck group acts transitively, so an invariant subset is empty or full. Pullback is faithful here by trace. This contradicts the choice of idempotent.

Make a common multiplication cover on which each corner bundle splits into identical lines. As for the cube, the square of a common multiple of the absolute projection determinants suffices, using the adjugates and then killing the torsion differences of the translates. The \(H_I\) are distinct by their row supports. There are no loops. In case irreducibility is lost on this cover, take one minimal nonzero invariant subsystem. Its deck translates span the full system by descent, as proved in the cube argument. Every translate has the same dimension vector since the deck action preserves slopes. The full representation is a direct sum of some of these translates, by adding simple submodules until they span. Thus the subsystem has the very same proportions \(p_I\) in (1). The square still vanishes on it.

Now pull back spatially along an integral multiple of \(V^t\) on both blocks, choosing \(V\) rational and generic. Distinct slopes remain distinct. A nonzero symmetric slope difference gives a nonzero polynomial condition to avoid, and only finitely many occur. The inverse update on bordering a principal minor is a nonzero symmetric rank-one difference. Its pullback still has rank one. The maps on the degree-one arrow spaces are injective. In detail, the difference line is pulled back from a nondegenerate line on a quotient surface indexed by a primitive integral vector in the rank-one direction. One can split off that surface by an integral basis change. Any residual flat twist on its complementary torus has vanishing cohomology unless trivial, so cannot occur for a nonzero arrow. On the surface the index is one and there are no sections, so all degree-one classes come from the surface. The composed map to the surface after spatial pullback is surjective. It has a section up to multiplication, obtained by clearing a rational right inverse. This proves injection by trace. Hence all the old matrix coefficients are still recovered from the new arrows. This argument also works for \(n<8\).

Rotate \(X\) to \(2H\) as in the cube. A common multiplication clears the mean slope denominators and a common twist subtracts this mean. In these last isogenies the corner lines remain distinct and the maps on Ext are injective. All final slopes are hyperholomorphic. This proves the lemma by density. The chart transfer and translated tensor average of [the cube](CUBE.md) apply to these systems as well. Here there are no loop coefficients to separate.

## Two operations on the laws

Block direct sum of the matrices \(K\) and concatenation of the columns of \(V\) give addition of independent laws. Multiplying a block of columns by \(\sqrt c\) scales its slope by \(c\ge0\). Thus the closure of their centered covariances is a convex cone.

For a symmetric eight by eight matrix \(U\) and a centered slope \(S\), the operation
\[
       S\longmapsto S(I+US)^{-1},\qquad p\longmapsto
                   \mathrm{const}\cdot p\det(I+US)^2                    \tag{2}
\]
followed by centering is again of type (1) when the displayed denominators are invertible and \(I-U\mu\) is invertible for the uncentered mean \(\mu\). In fact, put \(R=(I-U\mu)^{-1}\) and replace
\[
                 K\longmapsto K+V^t R U V,\qquad V\longmapsto R^t V.
\]
The update of \(K\) is symmetric since \(R U=U R^t\). Factoring \(I+U(VH_I V^t-\mu)\) gives the determinant formula by the determinant lemma. The inverse update gives the new uncentered slope plus the common constant \(-\mu R\). This proves (2) including the centering correction. Singular parameter choices can be avoided by arbitrarily small changes.

We use (2) to obtain an operation on a covariance \(W\) in the closed cone. Form a centered Gaussian variable \(S\) of covariance \(W\) and apply (2) to its moments. The resulting centered covariance is in the same closed cone. Indeed, first take any fixed law and sum \(m\) independent centered copies divided by \(\sqrt m\). Each fixed moment tends to the corresponding Gaussian moment. In its index expansion the nonvanishing leading terms are the pairings, since singletons give zero and any larger partition block costs a power of \(m^{-1/2}\). For the mass, first moment and second moment in (2), the squared determinant clears all denominators, leaving polynomials of degree at most 16 in \(S\). The Gaussian mass is positive near \(U=0\). Perturb \(U\) for each finite law if necessary and pass to the limit in these polynomials. Finally approximate \(W\) itself by covariances of fixed laws and use continuity of Gaussian moments. The argument requires only moments of bounded order. It does not assert that the Gaussian distribution is itself a quiver.

## A two-variable calculation

Write \(S=\sum s_P P\) on the 36 real symmetric three-letter Pauli words of the second marking. We use diagonal covariances for their coefficients. The four groups and variances are

| Group | Words | Variance per word |
|---|---|---:|
| \(A\) | III, XII, ZII | 3 |
| \(B\) | JJI, JXJ, JZJ | \(y\) |
| \(D\) | JIJ, JJX, JJZ | \(z\) |
| \(T\) | the other 27 symmetric words | 1 |

The initial point \(y=z=0\) is in the closed cone. Start with \(K=(-4I_2+5X)/3,\ V_0=2I_2-X\) on two spatial coordinates. The centered \(I,X,H\) coefficients have covariance \((81/100)I_3\) by the four principal minors. Embed their slopes by tensoring with \(u u^t\) for the twelve vectors \(u=e_i\pm e_j,\ 1\le i<j\le4\). Sum the twelve independent systems. In coordinates multiplied by eight, the embedding matrices contribute diagonal sums \(192,0,0,64\) on the four groups. Rescale to get the initial point.

At covariance \((3,y,z,1)\) perform the Gaussian operation with \(U=s P\) for each of the three \(P\) in group \(B\). Average the three output covariances. Write the variance increment as \(8s^2(a,b,d,f)+O(s^4)\). The linear and cubic terms vanish by sign symmetry. With \(F=SPS,\ G=SPSPS,\ l=2\operatorname{tr}(SP),\ q=l^2/2-\operatorname{tr}(SPSP)\), the coefficient of \(s^2\) before averaging is
\[
 \begin{split}
 &\mathbb E\big[(G-lF)\otimes S+S\otimes(G-lF)+F\otimes F+q S\otimes S\big]\\
 &\hspace{12mm}-(\mathbb E q) W-\mathbb E(lS-F)\otimes\mathbb E(lS-F).
 \end{split}                                                           \tag{3}
\]
This follows by multiplying \(S-sF+s^2G\) against the mass \(1+sl+s^2q\), then normalizing and centering. The result after averaging and division by eight is diagonal, with
\[
 \begin{aligned}
 f&=4+11z/4-29y/4, & a&=3f,\\
 b&=15/2+z^2/4+5yz/4-43y^2/6, &
 d&=15/2-3z^2/4-29yz/4 .
 \end{aligned}
\]
The [integer and rational calculation](../verify_09_limit.py) checks every entry. To evaluate a quartic use its values on each basis vector with weight three times the variance squared. For each pair of axes add its coefficient of bidegree \((2,2)\) times the two variances. That coefficient is the average on the sum and difference minus the two individual values. Six unisolvent pairs \((y,z)\) with nonnegative integer entries and \(y+z\le2\) prove the degree-two polynomial identity. Two further points give checks.

Normalize the average variance on \(T\) back to one. Taking \(8s^2\) as the time step gives the differential equations
\[
 \dot y=15/2+z^2/4-(4+3z/2)y+y^2/12,\qquad
 \dot z=(1-z)(15+7z)/2 .                                                \tag{4}
\]
The exact discrete step need not stay in the four groups. To justify the limit use the full covariance space, averaging (2) for the three Gaussian laws and dividing by the mean variance on \(T\). This step preserves the closed cone. On a compact neighborhood of any finite solution segment its polynomial moment formulas have uniformly nonvanishing denominators for small \(s\), are even in \(s\), and have a smooth expansion with remainder bounded by a constant times the squared time step. Its first derivative in time is locally Lipschitz in the input. It is tangent to the displayed family there by (3). The error from the solution after one step \(h\) is bounded by \((1+C h)\) times the previous error plus \(C h^2\). Iterating for a fixed finite time gives error tending to zero, also ensuring the steps stay in that neighborhood. Thus the solution at every finite time belongs to the closed cone.

From zero, \(z\) increases to one. The interval \(0\le y\le 2\) is forward invariant, since at its upper endpoint the derivative is \(-1/6-3z+z^2/4<0\). The first equation converges uniformly there to \((y^2-66y+93)/12\), strictly decreasing with unique root in that interval
\[
                         y_* = 33-2\sqrt{249}.
\]
Outside any open neighborhood of \(y_*\) the vector field eventually points toward that neighborhood with speed bounded below, proving convergence. Closedness gives the limiting covariance.

## Readout and checks

The four traces at \((3,y,z,1)\) are three times
\[
       (12+y+z,\ z-12-15y,\ 84+27y+3z,\ 12-5y+3z).
\]
The [receipt](../receipts/09_limit.json) checks the exterior operators in the second chart. At \(y=3,z=1\) the entire operator is \(T(Z)\), including its off-diagonal entries. Also, opposing first-block indices in a mixed second minor recover every entry of the spatial covariance. This verifies the full span requirement in [the Lagrangian test](LAGRANGIAN.md).

The squared projection for \(z=1\) is \(4(3y+11)^2/[5(9y^2+42y+113)]\). Substitution of \(y_*\) gives the stated value. Every open interval around it contains values from finite systems by the realization lemma, the closed cone argument and continuity at this positive trace. This proves the strict finite lower bound. The limiting covariance has \(y_*<2\), so the target \(y=3\) remains outside this specific trajectory.
