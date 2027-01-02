# Unbounded slopes with bounded second-character defect suffice

Work in either ambient family of dimension \(d=4,16\) on the [algebraic period chart](SPIN_CHART.md). Fix the sufficiently high polar unit \(L\) of [the one-equation test](ONE_POLE.md) with \(H=c_1(L)\) and put \(s=H^d\). For the central restriction \(E\) of a bundle on one length \(h\) generic period line, define
\[
 D(E)=\tfrac12\sum\lambda_i^2-
                       \frac{\operatorname{ch}_2(E) H^{d-2}}s .
\]
The slopes use \(H\) units as in [the second-character inequality](DEFECT.md). This defect is nonnegative. In any fixed rank assume only
\[
        \det G=1,\qquad
        \operatorname{ch}_2(E)=\alpha Z+\beta\theta^2,\qquad
                        0\ne\alpha\in\mathbb Q,\quad\beta\in\mathbb Q ,
\]
where \(G\) denotes the bundle on the jet. On the fourfold the class is restricted from the product. Neither coefficient has to stay fixed between jets. There are **no conditions on higher characters**. Then
\[
  \boxed{\quad \log h>C(1+D(E))^{d/2}
          \quad\Longrightarrow\quad\text{the ordinary class criterion}.\quad} \tag{1}
\]
The constant depends on the fixed family, rank and line. In particular on the fourfold \(D(E)=o(\sqrt{\log h})\) suffices, **even if individual slopes and the polar part grow arbitrarily fast**.

This is a less restrictive sufficient condition than [the original slope test](LINEAR_COST.md) when polar characters may vary. On rank-five representatives of \(5+y_h|_X\) themselves the defect is comparable to the squared maximal slope up to fixed constants. The broader version applies for instance to the **middle** of a rank-five monad with any fixed number of polar lines at arbitrary levels. Its second character has an extra polar square. A bounded-defect subsequence of such middle terms alone would suffice. There is no assumption on their filtration lifting to the jet. The [opposite nonsplit ends](STRICT_FIVE.md) give a separate obstruction to bounded defect when the cohomology has the prescribed full character.

## The plane difference

Use a finite flat projection to \(\mathbb P^d\) by \(H\) on the center and take the general flag down to a plane with inverse image \(S\), then a line. Lift the \(p=d-2\) equations for \(S\) to the period jet by relative generation and cohomology and base change for the fixed high line. Their intersection is smooth over the jet by smoothness on the center. In what follows choose the center equations in the image of the ambient linear system if it is the one used for the projection.

Let \(\Delta\) be the difference of the plane indices of [the ordered columns](ORDERED_COLUMNS.md) for \(F=E|_S\). Then
\[
                            0\le\Delta\le sD(E)+O(1).                 \tag{2}
\]
Here are details also for the higher dimension. Project each semistable slope factor of \(E\) separately. By the same finite pullback and line argument as in [the plane proof](PLANE_DEFECT.md), each resulting list has summands
\[
          \lambda-c+u_i,\qquad c=(\kappa_Y+d+1)/2,
        \qquad |u_i|\le C_0,\quad \sum u_i=0 ,
\]
where \(K_Y\equiv\kappa_Y H\). The rank of the factor multiplies by \(s\). The proof of (4) there uses a cotangent bundle of type \(\mathcal O(1)^{d-1}\) in this dimension, so the same bound applies. In particular this \(c\) equals \((\kappa_S+3)/2\).

Use the concatenation of these lists first. Its plane index minus that of \(F\) is \(sD(E)+O(1)\). Indeed its half sum of squares is \(s\sum\lambda_i^2/2+O(1)\) since \(\sum\lambda_i=0\). By the three highest index coefficients as in [the regularity calculation](QUADRATIC_REGULARITY.md) the projected second character on the plane is \(\operatorname{ch}_2(E)H^{d-2}+O(1)\). The constants use the fixed geometry and rank. For the **actual** splitting of the restriction to the line, the sum of squares cannot increase. The filtration restricts exactly on a general line, and intersecting each subbundle with the filtration bounds its degree by the sum of the corresponding top degrees from the pieces. Thus the actual list is majorized by their concatenation. Their sums are equal, so the same order holds for the plane indices. This proves (2). The lower bound also follows directly from the two outer cohomology bounds on the plane.

## A test on the whole jet or just on a surface neighborhood

Use the twists of [the ordered-column construction](ORDERED_COLUMNS.md) on the normal neighborhood of order \(n_0\) there. By (2), its determinant degree \(m\) and the required normal order are both \(O(1+\sqrt{D(E)})\). For ambient bundles all such orders are available. The [signed determinant formula](MIXED_FRAME.md) gives the pole test, with the same nonzero coefficient of \(Z\) and changed polar coefficient. The [period return](SUPPORTED_PERIODS.md) needs \(\log h>C'(m+1)^d\), proving (1). The equation degrees in that return are independent of the two coefficients. In fact the prescribed projected value is used at the central point, and need not be imposed by equations on the entire parameter space.

For a bundle on the surface neighborhood alone assume the restriction condition on the half trace of the Atiyah square with ambient forms in [the signed determinant formula](MIXED_FRAME.md), with the same central value hypothesis. Use \(D(F)\) on the reduced surface instead, dividing by \(s\). The same proof in dimension two gives \(\Delta\le sD(F)+O(1)\) by projecting the surface itself. It is enough to have
\[
        n\ge C_1(1+\sqrt{D(F)}),\qquad
                 \log h>C_2(1+D(F))^{d/2}.
\]
The constants use the same fixed surface intersection data. Both versions also work directly with \(\Delta\) in place of the defect, changing the constants. No product of the individual column twists is used to count scalar equations.

## Removing the determinant restriction

For an ambient bundle of fixed rank \(r\) one may instead assume that the central class
\[
                   2r\operatorname{ch}_2(E)-c_1(E)^2
\]
has the required form. Apply the above test to the bundle of endomorphisms, which has trivial determinant on the entire jet. Its slopes are \(\lambda_i-\lambda_j\) by tensor semistability in characteristic zero. Indeed tensor the two filtrations, group by sums of slopes, and use semistability of each graded tensor product in codimension one. The dual has the negative list. Hence
\[
 D(\mathcal End E)
      =2rD(E)-\left(\sum\lambda_i\right)^2
                    +\frac{c_1(E)^2 H^{d-2}}s
           \le 2rD(E)
\]
by Hodge index. This includes \(c_1(E)\) an arbitrary polar multiple. On a full point jet, one may also start with a perfect class represented by a bundle on the open complement of a closed set of dimension at most \(d-3\), if the bundle supplies the required ambient form class on the chosen neighborhood. A general surface misses that set. Use (2) on the surface or the same projection estimate on a central reflexive extension. In the latter case the generic flag avoids the nonbundle locus on the final surface, the step through the general line needs only torsion-free factors, and the top three index coefficients are unchanged by modifications in codimension at least three.

By [the normalized integral tower](WHOLE_TOWER.md), a positive answer to (1) would return a single rank-five bundle over the full period base, with the exact joined integral classes after a fixed multiplier for that choice of tower. This test is unconditional as an implication. I have not found an input sequence with the required defect growth.

[Check 297](receipts/297_defect_return.json) checks the projected degrees, the change to endomorphisms, the arbitrary-gap case and the two exponents.
