# Rank five at the Gaussian center

There is a version of [the fourth-degree obstruction](SIXTH_DEGREE.md) which needs **no family of semistable sheaves**. Let \(R\) be a slope-semistable reflexive sheaf on the single marked Gaussian sixteenfold \(B\), with
\[
   1\le r=\operatorname{rk}R\le5,\qquad c_1(R)=0,\qquad
                    \operatorname{ch}_2(R)=bZ,\quad b>0 .
\]
Suppose \(\operatorname{ch}_3(R)=0\), or more generally that this third character is killed by the seven period lowerings. Then
\[
               \frac{\int_B\operatorname{ch}_4(R)\,\theta^{12}/12!}
                    {\int_B \theta^{16}/16!}\ \ge\ \frac9{455}\frac{b^2}{r}.       \tag{1}
\]
For \(r\le4\) there is no third-character hypothesis. In particular a rank-five complex on \(B\) of full character \(5+bZ\) that is a bundle outside codimension at least five cannot have a semistable reflexive extension. This applies even to an isolated central complex. A complex lifting on all seven branches has the required lowerings on its third character. For this statement \(R\) can be the double dual of its degree-zero cohomology since the characters agree through degree four.

## Keeping all factors at slope zero

Choose saturated stable factors of slope zero and take their reflexive hulls \(G_i\), of ranks \(r_i\). Denote the number of factors by \(s\), their first classes by \(h_{M_i}\), and their effective codimension-two defects by \(W_i\) as in [the branch argument](SIXTH_DEGREE.md). Use Hermitian matrices with the conventions of [the trace proof](TRACE_BOUND.md). We have
\[
   \sum_i M_i=0,\qquad \operatorname{tr}M_i=0,\qquad
   bZ=\sum_i\operatorname{ch}_2(G_i)-\sum_i [W_i].
\]
Consider the real space of vectors \(v\in\mathbb R^7\) with
\[
              \operatorname{tr}(M_i\,i g(v))=0\quad\text{for all }i,
              \qquad g(v)=\sum_{j=0}^6 v_j g_j .
\]
The \(i\) multiplying \(g(v)\) is the imaginary unit. Write \(k\) for the dimension of this space. We have \(k\ge8-s\ge3\).

For all sufficiently small \(v\) in this space vary the flat metric and quaternionic structure, keeping the complex structure of the Gaussian product fixed. Use
\[
             H=I+i g(v),\qquad
              J_v(z)=H\epsilon\bar z/\sqrt{1-|v|^2}.
\]
Indeed \(H\bar H=(1-|v|^2)I\), the matrices commute with \(\epsilon\), and \(J_v\) is an antilinear isometry with square \(-I\) for the convention \(z^tH\bar z\). Its infinitesimal action on forms has lowering proportional to \(N_{\bar H}\), since on the holomorphic entries \(p\) the substitution is \(H q\) times the scalar. Thus \(Z\) is invariant for the new unit quaternions. Also \(\operatorname{tr}(H^{-1}M_i)=0\), so every hull has slope zero.

All hulls stay stable near zero. For instance embed each into a sum of sufficiently positive fixed polar lines by dual generation of its dual and reflexivity. For a rank \(j\) subsheaf of first matrix \(T\), wedging gives \(jaI-T\) positive semidefinite for one fixed exponent \(a>0\). Indeed it is an effective divisor class, hence nonnegative on all elliptic directions by translation and density of rational axes. Stability at the original polarization gives \(\operatorname{tr} T\le-1\) by integrality for \(0<j<r_i\). Since \(H^{-1}\) tends to \(I\), one has
\[
        \operatorname{tr}(H^{-1}T)
          \le ja\operatorname{tr}(H^{-1})-
            \lambda_{\min}(H^{-1})(16ja+1)<0
\]
uniformly near zero. This controls all possible subsheaves.

Apply the degree comparison in [the branch proof](SIXTH_DEGREE.md) at each of these metrics. It uses [Verbitsky, Corollary 3.24, Theorem 3.19 and Claim 3.16](https://arxiv.org/pdf/alg-geom/9712012#page=29), the primitive first-class comparison and Wirtinger's inequality. The following conclusions hold for every small \(v\).

* Each hull has a hyperholomorphic connection for that metric. Its singular set and each \(W_i\) are trianalytic.
* Each first matrix defines a form invariant for both \(J_0\) and \(J_v\). Hence
\[
                             M_i g(v)=-g(v)M_i .
\]
Indeed the form is invariant under the product \(J_v J_0^{-1}=H/\sqrt{1-|v|^2}\). Differentiating \(\bar H M_i\bar H=(1-|v|^2)M_i\) gives the assertion.
* At smooth points of the components just mentioned, the tangent spaces and their ordinary orthogonal complements are invariant under \(J_0\) and all \(g(v)\). For the tangent space use the same product and complex linearity. For the normal space use skew adjointness of the real generators.

These deductions only need the comparison for spanning vectors and zero. There is no assumption that connections for different metrics are equal.

## Normal dimensions and a splitting

Rotate the real directions so the first \(k\) generators are active. This does not require a lattice symmetry. The orthogonal rotation on tangent matrices can be made by the exponentials of \(g_i g_j\), which rotate the real generator plane and preserve \(Z,\theta,J_0\). Denote the first three-generator product by \(D=g_0g_1g_2\). It is a real symmetric involution with eigenspaces \(B_+,B_-\) of complex dimension eight. These denote tangent spaces here. Each \(M_i\) anticommutes with \(D\), so each divisor form has one index in each space, counting holomorphic and antiholomorphic indices together.

Any nonzero complex invariant space for the first three generators has dimension at least two, since the first two generators anticommute and square to \(-I\). In dimension two it lies entirely in one eigenspace of \(D\), since \(D\) commutes with those three. For four generators the fourth exchanges the eigenspaces, so the minimum becomes four. For five generators the product of five is central in their algebra and squares to \(-I\). Its two eigenspaces in a nonzero common invariant space also preserved by the antilinear \(J_0\) are exchanged by \(J_0\). Each is invariant for the first four generators. Thus the minimum for such a space is eight.

## Why three or four directions cannot be the last ones

If \(k=3\), all five hulls are lines. More generally suppose all hulls are lines and \(k\ge3\). Each normal space of a \(W_i\) is a quaternionic line in one eigenspace of \(D\). Consequently \([W_i]\) has no component with two indices on each side. Indeed translation averaging the integration current represents the class by a constant form, averaging normal volumes. For every line hull the square of its first class has two indices on each side.

Look at the matrix \(T(bZ)\) in [the trace convention](TRACE_BOUND.md) restricted on both row and column to mixed pairs, one holomorphic index on each side for the row and one antiholomorphic index on each side for the column. Partially transpose the two minus indices. A line with off-diagonal Hermitian block \(X\) contributes a matrix of rank at most one. Its mixed minor before transposition has entries \(X_{ad}\overline{X_{cb}}\) at \((a,b),(c,d)\). The partial transpose gives \(X_{ab}\overline{X_{cd}}\). But for \(Z\) the resulting matrix has rank **16**, with nonzero eigenvalues 8 and 24. This contradicts \(s\le5\).

If \(k=4\) and some hull has higher rank, there must be exactly four hulls of ranks \(2,1,1,1\). The rank-two hull has first matrix \(M\ne0\), since otherwise the other three sum to zero and \(k\ge5\). There are no \(W_i\) and the singularities of all hulls have codimension at least four. On the complement of the hull singularities the original reflexive sheaf has a filtration by those bundles. This uses extension across the remaining codimension-three defects as in [the branch proof](SIXTH_DEGREE.md). Thus the third character is the ordinary rank-two formula plus the line contributions. With \(x=h_M\) and the three line classes \(y_i\), it is
\[
       \operatorname{ch}_3(R)
        =\tfrac b2 x Z-\tfrac14 x\sum_i y_i^2
                       -\tfrac1{12}x^3+\tfrac16\sum_i y_i^3 .          \tag{2}
\]
The third character is unaffected by the omitted codimension-four set. All cubic terms in the first classes have three indices on each side.

For any transverse generator \(g\) among \(g_4,g_5,g_6\), the lowering \(N_g\) exchanges sides on a holomorphic index. Both \(N_g x\) and \(N_g y_i\) are pure sums on the two sides. The component entirely on \(B_+\) in \(N_g\) applied to (2) is just
\[
                        \tfrac b2 (N_g x)|_+\wedge Z|_+ .
\]
The restriction \(Z|_+\), read as a matrix of pairs, has a row which is a nondegenerate antiholomorphic two-form on the eight-space. Wedging this row with a two-form is injective, by symplectic linear algebra. The same holds on \(B_-\). Under the third-character hypothesis \(N_g x=0\). The active lowerings already kill \(x\) by anticommutation and quaternionic invariance. A divisor killed by all seven is scalar polar by [the word computation](SIXTH_DEGREE.md). Its trace is zero, contradicting \(M\ne0\).

If the third character is itself zero there is a shorter test. The component of (2) with five plus indices and one minus is \(\tfrac b2 x Z|_+\). The same nondegenerate row and its conjugate make this injective on the mixed first class, giving the contradiction directly. The cases requiring a third-character test have rank five.

## Applying the plane inequality

We are left with \(k\ge5\). All \(W_i\) vanish, and the singular sets of the hulls have codimension at least eight. As before, the filtration extends on the complement of these singularities. The sum of the fourth characters of the hulls is then the fourth character of \(R\). Apply the last part of [the branch proof](SIXTH_DEGREE.md) directly at the Gaussian point, using the original \(J_0\). The rational induced structures and rational quaternionic planes are already dense there. This gives (1).

[Check 174](receipts/174_central_energy.json) verifies the metric identities, the rank 16 by exact polynomial projectors, the two nondegenerate rows and the wedge injections. It also shows why retaining the color operators matters when counting the possible first matrices.
