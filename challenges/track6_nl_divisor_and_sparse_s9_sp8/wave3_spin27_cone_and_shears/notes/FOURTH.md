# A stronger fourth-character bound at equality

Keep the normalization of [the relation test](RELATIONS.md). At any nonzero equality case put \(r=\operatorname{rk}D,\ \operatorname{ch}_2=aZ,\ \lambda=48a\) and \(\rho=rc/\lambda^2\) with the translation pairing coefficient \(c\). Equivalently, using the computed coefficient 2112 for \(Z^2/2\),
\[
          \frac{\operatorname{ch}_4}{r}
        =\left(\frac a r\right)^2\,\frac{12\rho}{11}\,\frac{Z^2}2 .
\]
The earlier lower bound \(1/36<\rho\) can be strengthened to
\[
                   \boxed{\quad 11/27\le\rho\le1.\quad}
\]
For projectively flat factors in the real symmetric chart the lower bound increases to **\(11/21\)**. These are necessary bounds. No assertion of attainability of the endpoints is required.

## A two-plane test for general vertices

Use \(Z\) itself to form the trace map \(t_Z\) on translation pairs in the first marking. For increasing pairs its entries are those of \(T(Z)\) with the quaternionic exterior change on the output, as in [the relation calculation](../verify_08_relations.py). Allow either order by antisymmetry. Restrict every output to the plane with complex indices \(0,1,8,9\). Write
\[
  R_{ij,kl}=[t_Z(e_i e_j)t_Z(e_k e_l)]_{0,1,8,9},\qquad
  W_{ij,kl}=R_{ij,kl}-R_{ik,jl}+R_{il,jk}.
\]
Here the bracket takes the coefficient of the top exterior word on the plane. The three pairings are exactly the fourth trace for \(Z^2/2\).

Take the central class \(z_u-t(u)/r\), where \(t\) uses the actual character. Its trace is zero. Apply formula (5) in [the trace proof](TRACE_BOUND.md) for each flat quaternionic metric and keep the two-plane term as in [the triangle proof](TRIANGLE.md). Dividing by \(a^2/r\) gives
\[
                    R(u,u^\natural)-
                 \frac{12\rho}{11} W(u,u^\natural)\ \ge0 .
\]
In this notation \(u^\natural\) acts on translation indices by conjugation and \(e_{2i}\mapsto e_{2i+1},\ e_{2i+1}\mapsto-e_{2i}\). For
\[
    u=e_1 e_9-e_3 e_{11}-e_5 e_{13}-e_7 e_{15},\qquad
    f=\sum_i e_{2i}e_{2i+1}
\]
the pairs \(R,W\) are \((-256,-576)\) and \((4608,4224)\), respectively. The first gives the new lower bound and the second recovers the upper endpoint. [The integer check](../receipts/13_fourth.json) rebuilds the trace map using the 120 axes. The plane here is a limit of metric contractions. It would take an additional argument to infer exactness in the full Ext algebra from vanishing only on that plane.

## A variance test for real symmetric slopes

Assume the vertices are projectively flat with slopes \(H\otimes S\), \(S\) real symmetric. Sample them proportionally to rank and rescale all slopes by \(\sqrt{r/a}\), so that the averaged second character is \(Z\). By [the spatial covariance identity](../verify_09_limit.py) the coefficients \(s_P=\operatorname{tr}(P S)/8\) have diagonal covariance with entries 3 on the identity and five \(C_j\), 1 on the rest. Define
\[
        D(S)=\sum_{j=1}^5 s_{C_j}^2-s_I^2,\qquad
        J=\sum_{j=1}^5 \Lambda^2 C_j-I_{\Lambda^2}.
\]
We have \(D(S)=\operatorname{tr}(J\Lambda^2 S)/48\). Indeed the signed sum of \((\operatorname{tr}P S)^2+2\operatorname{tr}(P S P S)\) vanishes by polarizing the Hopf identity \(\sum(v^t C_j v)^2=|v|^4\). Subtract the two trace types instead and use the elementary second minor trace formula. [The reader](../verify_13_fourth.py) checks all 666 coefficients as well.

Every product of two second minors occurs in a fourth minor of \(H\otimes S\), by using two indices from each of the opposite blocks. Consequently the second moment of \(D\) is \(12\rho/11\) times that of a Gaussian with the specified covariance. Indeed the averaged exponential for this Gaussian is \(e^Z\) by Wick expansion, with the same second character. In Gaussian units \(D\) has mean \(5\cdot3-3=12\) and second moment \(12^2+2\cdot6\cdot3^2=252\). Hence on the actual list
\[
                  0\le\operatorname{Var}D
                     =252\cdot12\rho/11-144 .
\]
This gives the stated lower bound. Equality requires \(D(S)=12\) on every vertex in the rescaled units. In particular a vertex with zero spatial slope excludes that endpoint. The proof uses the real symmetric form of the slopes and positivity of the rank weights. Applying this extra bound in the unrestricted quaternionic chart would require a separate argument.
