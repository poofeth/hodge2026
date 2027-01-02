# A plane bound independent of the largest slope

Let \(X\) be a smooth projective fourfold over an algebraically closed field of characteristic zero. Fix \(H=e\theta\) very ample with \(\theta\) ample, \(K_X\equiv k\theta\), \(v=\theta^4\) and \(s=H^4=e^4v\). Use slopes in units of \(\theta\), so
\[
          \lambda(E)=\frac{c_1(E)\theta^3}{v\operatorname{rk} E}.
\]
For a bundle \(B\) of fixed rank, let \(\lambda_i\) be its slope filtration list with repetitions and put
\[
     D(B)=\tfrac12\sum_i\lambda_i^2-
                              \frac{\operatorname{ch}_2(B)\theta^2}{v}.
\]
Use a finite flat linear projection \(\pi:X\to\mathbb P^4\) with \(\pi^*\mathcal O(1)=H\). There is a sum \(A\) of lines on \(\mathbb P^4\) of rank \(s\operatorname{rk} B\). For a general flag plane with inverse image \(S\), this sum satisfies
\[
 \begin{split}
 h^1(S,B(jH))&\le \chi(A|_{\mathbb P^2})-\chi(B|_S)
                        = e^2 v D(B)+O(1),\\
 h^2(X,B(jH))&\ge \chi(B(jH))-\chi(A(j)).
 \end{split}                                                          \tag{1}
\]
The first bound holds at **every** twist with no dependence on \(\max|\lambda_i|\). The constant depends only on the rank, \(k,e,v\) and \(\operatorname{td}_2(X)\theta^2\). Put \(T(a)=\prod_{i=1}^4(a+i)/24\). The line exponents grouped by each slope \(\lambda\) of rank \(b\) have the form
\[
        a_i=\lambda/e-c+u_i,\quad
          c=(k/e+5)/2,\quad
          \sum_{i=1}^{s b}u_i=0,\qquad |u_i|\le C .                  \tag{2}
\]
In particular, at zero twist,
\[
 \chi(A)=\frac v{24}\sum_i
             \left(\lambda_i^4-2k\lambda_i^3\right)
                        +O\left(1+\sum_i\lambda_i^2\right).           \tag{3}
\]
The two sums in (3) use the slopes on \(X\), with their original rank multiplicities. In the proof we give the splitting argument so the constant in (2) is uniform over the changing semistable factors.

## Splitting along a general line

For each torsion-free semistable factor \(E\) of \(B\) of slope \(\lambda\) take \(G=\pi_*E\). By adjunction the maximal slope of \(G\) is at most \(\lambda/e\). Indeed a maximal semistable subsheaf pulls back to a semistable sheaf with respect to \(H\) and maps nontrivially to \(E\). Here is the pullback argument. On the normalization in a finite Galois closure, use the pulled-back hyperplane polarization and take pullbacks of sheaves modulo torsion. A saturated destabilizing subspace on \(X\) would still destabilize on that normalization, since in codimension one all the torsion-free sheaves and quotients are free over the local discrete valuation rings. Degrees scale by the cover degree. The maximal destabilizing subspace on the Galois closure is invariant by uniqueness, so it descends generically to projective space. The saturated subsheaf there pulls back to the given one in codimension one, again by the discrete valuation rings. Thus it would destabilize downstairs. The maximal subsheaf on the normalization exists by discreteness of degrees, boundedness using an embedding into positive lines, and taking largest rank at maximum slope.

For a rank \(q=sb\) sheaf \(G\), the largest general-line splitting degree is at most
\[
                         \mu_{\max}(G)+q-1.                           \tag{4}
\]
For clarity, use the incidence argument of the [Grauert and Mülich theorem](https://ncatlab.org/nlab/files/HuybrechtsLehn.pdf#page=70). On an open set of lines the restrictions are bundles with the same splitting. At a gap of size at least two the high summands form an intrinsic subbundle, algebraic in the line by the evaluation of sections after the cutoff twist. Its derivative with respect to changing the line at a fixed point lies in the Hom from this subbundle to the quotient tensored by the cotangent of the point projection. On a line this cotangent is a sum of \(\mathcal O(1)\). Indeed the tangent consists of maps from the two-dimensional defining space modulo the point to the fixed ambient quotient by that space. Thus the derivative vanishes by the gap. As the open set of lines through a general point is irreducible, in characteristic zero this gives a single subspace at the generic point. More explicitly, on a rational chart in the directions through that point the subspace coordinates have all derivatives zero in those directions, so belong to the point field. Saturate downstairs. On a general line this subsheaf and its quotient are locally free, and the subbundle agrees generically with the high summands, hence everywhere by saturation. Its mean degree cannot exceed \(\mu_{\max}(G)\). Use the first gap of at least two, or the full list if there is no gap. This proves (4).

Riemann-Roch gives the mean line degree \(\lambda/e-c\) by comparing the top two index coefficients as in [the projection proof](QUADRATIC_REGULARITY.md). Thus (4) gives \(u_i\le |c|+q-1\). The sum zero gives \(|u_i|\le q(|c|+q)\), proving (2). Form \(A\) by using all the summands found this way for all the factors.

## Using the flag

The restrictions of the factors and their successive exact sequences to a general flag are torsion-free and exact on each member. For example, embed each torsion-free factor in a sum of lines and avoid the associated components of the finitely many cokernels at the next cut. Apply the same argument to the sequence terms and proceed in order. Finite pushforward and restriction are compatible here. This is also a way to choose a flag with general line and all the required properties at once.

For the restriction of \(G\) to each flag space of dimension \(a\ge2\), the section dimension is bounded by that of the corresponding split sum. Iterate the hyperplane sequence from sufficiently negative twists. In top cohomology iterate from sufficiently positive twists by Serre vanishing. At a step from \(a-1\) to \(a\) the resulting bounds are exact for line sums. For top cohomology use
\[
 h^a(G_a(j))\le h^a(G_a(j+1))+h^{a-1}(G_{a-1}(j+1)).
\]
The line-sum equality follows by the vanishing of intermediate line cohomology on projective space. Sum the bounds over the filtration by subadditivity. Thus on the plane \(h^0+h^2\) is bounded by the split index, and on the fourfold \(h^0+h^4\) is bounded by the split index. This proves both inequalities in (1) by the Euler identities. These arguments do not require local freeness of the separate factors.

To check the numerical errors, write \(n=\operatorname{rk} B\). The plane difference is constant in \(j\) by equality of rank and first degree. By Riemann-Roch it is
\[
  \tfrac12\sum a_i^2-\operatorname{ch}_2(\pi_*B)\cdot H_{\mathbb P^4}^2.
\]
Expand the first term using (2). The second, by the \(j^2\) coefficient upstairs, is
\[
 e^2\operatorname{ch}_2(B)\theta^2
 -\tfrac12 e^2 k v\sum_i\lambda_i+n\operatorname{td}_2(X)H^2
 -\tfrac52 s\sum_i(\lambda_i/e-c)-\tfrac{35}{12}sn .
\]
The linear terms cancel exactly. This proves the first equality estimate. Finally
\(24T(a)=a^4+10a^3+35a^2+50a+24\). Using (2), the coefficient after the fourth power is \(10-4c=-2k/e\) in the variable \(\lambda/e\), with bounded errors beginning at the square. This proves (3).

[Check 293](receipts/293_plane_defect.json) tests the index, the two-sided flag sums and the cancellation of the cubic error. [The application to opposite ends](STRICT_FIVE.md) uses both parts of (1).
