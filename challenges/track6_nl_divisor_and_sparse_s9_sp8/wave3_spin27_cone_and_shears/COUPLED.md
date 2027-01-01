# A four-block transform with line neighbors on the missing axis

There is a regular inverse transform of four copies of the rank-448 system for which the projected split system reaches the missing line axis. **2,304 tuples have zero spatial slope and 27,648 have spatial rank one** before centering. Every rank-one tuple is joined by two steps to the zero-slope set, each step a single edge. The arrows in the full product survive restriction to the marked sixteenfold. This gives actual Ext classes between the appropriate split lines.

The transformed bundle after the stable return has six simultaneous horizontal directions. This example supplies new split incidences. Its projection fraction is lower than the best bound in [the rotated construction](ROTATION.md). The Ext classes on the split system have to survive additional differentials to give extensions of the stable factors.

## The matrix and the pencil

Write \(P=C_4,\ Q=C_5,\ D=3C_1+4C_2+5C_3\), in the notation of [the return](RETURN.md). Order the last bit first. Let \(S_i\) be one of the \(48^2\) block diagonals of two four-space reflections, with weight the product of their ranks divided by \(448^2\). Set
\[
              X_i=S_i+P,\qquad Y_i=PS_i-I .
\]
Their stack has squared length matrix \(4I\) and \(X_i^tY_i\) is symmetric. Set
\[
  A=7C_1+C_2-5C_3,\quad G=(5I+4PA)/35,\quad u=4/9,\quad s=8/5 .
\]
Here \(A^2=75I\) and \(A\) anticommutes with \(P,Q,D\). The matrix \(G\) is orthogonal of determinant one and commutes with \(D,Q\).

Take the exterior product of four input systems and a trivial line, in spatial dimension 24. Twist the slopes so that the matrix becomes
\[
 M_{ij}=
 \begin{pmatrix}
 X_i &0&I\\
 0&X_j&(2/3)G^t\\
 I&(2/3)G&(P+uGPG^t+sQ)/2
 \end{pmatrix}.                                                    \tag{1}
\]
Use the generator \(\operatorname{diag}(D,D,-D)\). The negative sign makes both off-diagonal twists anticommute with it. The auxiliary trivial line needs no arrows. The equation is \(b^2=-o\) for this generator, up to a common nonzero factor. Denominators are cleared before transformation as in [the two-block proof](ROTATION.md).

Take a full Poincare transform, split on a common cover, translate and restrict to the last eight spatial coordinates. Up to a common scale and sign the output slope and relative mass multiplier are
\[
 \begin{split}
    V_{ij}&=\tfrac12(M_{ij}^{-1})_{33},\\
    H_{ij}&=X_i^t(uGY_j+sQGX_j)+Y_i^t GX_j,\qquad
    d_{ij}=\det H_{ij}=2^8\det M_{ij},\qquad d_{ij}^2 .
 \end{split}                                                       \tag{2}
\]
Indeed, where \(X_i,X_j\) are regular put \(R_i=Y_i X_i^{-1}\). The Schur complement in (1) is half of
\[
                B=R_i+uGR_jG^t+sQ .
\]
Then \(V=B^{-1}\) and \(H=X_i^t B G X_j\). The determinant identity extends polynomially. The two expressions for \(V\) are used only where defined.

[Verifier 35](verify_35_coupled.py) tests every one of the \(48^4=5,308,416\) integer matrices \(12^2\cdot35\cdot45\,H\) modulo \(1,000,000,007\). Every matrix passes pivot elimination, so every rational determinant is nonzero. The test needs only nonzero pivots, with no division. This check is exact. The optional temporary C++ loop uses signed 64-bit arithmetic. Initial dot products have magnitude at most \(16\cdot10^{12}\), and each reduced pivot difference is smaller than \(2\cdot10^{18}+10^{11}\). A second check compares both determinants on a grid of the 25 pairs of coranks. At \(G=I\) the two matching kernels instead give a singular corner.

## The restricted arrows

The common shift of the transformed bundles is 24. The product and splitting argument of [the return](RETURN.md) therefore gives irreducible curved arrows on line vertices in 24 spatial coordinates with the desired rank proportions. Take one simple coefficient summand there. Write \(F_{ij}\) for the bottom block row of \(M_{ij}^{-1}\).

The restriction of \(F_{ij}\) to each one of the four input four-spaces is injective. To see this, suppose an input supported on the first site has inverse image \((x,y,0)\). Thus
\[
        X_i x\text{ is supported on the first site},\qquad
        X_j y=0,\qquad x+(2/3)G y=0 .
\]
Write \(S_i=\operatorname{diag}(S,T)\) and \(P_{12}=K=JX\). The second component of \(X_i x\) is zero. It follows that \(x\) lies in the kernel of \(X_{i'}\) for \(S_{i'}=\operatorname{diag}(K T K^t,T)\). This is a legal replacement because \(T\mapsto K T K^t\) permutes the list. Now \((x,y,0)\) lies in the kernel of \(M_{i'j}\). It vanishes. The same proof covers the other three sites by changing the slot that carries the input.

Every arrow originally changes just one site by a symmetric matrix of spatial rank one. The inverse difference formula and injectivity on both ends show that its projected difference still has spatial rank one. On the torus the change has complex rank two. Pullback is injective on each arrow space by the quotient surface argument of [the projected product](LIMIT.md). Even when some projected slopes agree, distinct tuples have distinct block rows \(F_{ij}\). Otherwise the common row annihilates the difference of the two matrices in (1). Restricting to a changed input slot contradicts injectivity there. Thus a common generic translation before restriction separates all equal-slope tuples by their flat parts. Indeed the differential of the translation map to the restricted flat character is given up to common units and the two elliptic signs by that row. Finitely many proper coincidence loci, including any finite torsion differences to be removed by subsequent fixed covers, can be avoided. The coefficient matrices remain irreducible.

Restriction carries the curved square to the square for \(-D\) because the generator preserves the restricted space. Reverse the sign by rescaling the arrows. Subtract the mean slope, a permissible twist by graded cyclicity. The stable return of [the graph argument](RETURN.md) now applies in dimension sixteen.

## Which corners touch the line axis

Let \(a_i=\dim\ker X_i\). The dimensions \(0,1,2,3,4\) occur \(368,864,736,288,48\) times. We have
\[
                 \operatorname{rank} V_{ij}=8-a_i-a_j .               \tag{3}
\]
In fact the kernel is the sum of \(\ker X_i\) and \(G\ker X_j\), by solving (1) on inputs \((0,0,z)\) whose last output is zero. The sum is direct by nonsingularity of (1). The [full census](receipts/35_coupled.json) follows.

A matched pair has \(a_i=4\) exactly when \(S=K T K^t\). When \(a_i=3\) the difference \(S-K T K^t\) has rank one. For two orthogonal reflections this means that the positive subspaces are nested with dimension difference one. Indeed the kernel of the difference of projections is the sum of the two common eigenspaces. These are incidences of the rank-448 system, which carries arrows both ways on every cover. There are exactly two adjacent matches, obtained by replacing either entry. The 288 ordered choices in a single pair account for the two orientations of the 144 covers. In (3) a rank-one tuple has one such pair and one matched pair. This gives **55,296** incidences with rank-zero tuples. They move onto the axis \(-\mu Q\) after centering.

## Exact size of the correction

The character can be computed by first setting \(G=I\) in the polynomial expressions for the weighted minors. Indeed the first intermediate character is the character \(\chi\) in [the critical transform](SIX.md). The second is the same with slopes multiplied by \(u\) and conjugated by \(G\). The latter conjugation fixes \(\chi\), since \(G\) is a rotation generated by the retained brackets \(PC_k\) for \(k=1,2,3\). Multiplication, twist by \(sQ\) and the last inverse act on these characters. For regular intermediate corners this is just the Schur formula. For all corners it is the same polynomial identity. After multiplication by the determinant, a minor of an inverse is a complementary minor. Applying this in (1) or to the two input stacks gives the same identity on the dense regular set and hence everywhere.

These operations preserve the six directions and the extra \(N_I\) as in [the regular critical transform](ROTATION.md). By the [invariant count](receipts/27_singlets.json) the first character is a multiple of \(h_Q\) and the second is in the span of \(Z,h_Q^2\), even without color averaging. Write the mean as \(\mu Q\) and the centered character as \(wZ-d h_Q^2/2\). For perturbations of \(sQ\) by \(tQ\) or \(tI\) write \(d_Q,d_I\) for derivatives of \(d_{ij}\) at \(t=0\). Write \(E\) for the original product probabilities and \(m=E d_{ij}^2\). Then
\[
  \mu=\frac{E(d_{ij}d_Q)}{8m},\qquad
  w=\frac{E d_I^2}{192m},\qquad
  3w-d=\frac{E d_Q^2}{64m}-\mu^2 .
\]
This uses the Pauli coefficients \(\operatorname{tr}V/8\) and \(\operatorname{tr}(QV)/8\). In the covariance of \(Z\) both variances are three.

[Verifier 36](verify_36_moments.py) reduces the sum by 48 simultaneous symmetries. It uses a basis for the positive and negative eigenspaces of each reflection, including the determinant factors for the changes of basis. On eigenvectors of signs \(p,q\), the unperturbed interaction vanishes unless \(p=-q\). In that case it is the compression of
\[
          2\big(p(1-u)I-(1+u)P-sQ-psPQ\big).
\]
The \(I\) perturbation acts only on equal signs, by \(2(I+pP)\). Thus only eight positive columns across the four sites contribute to \(d_{ij},d_Q\), and only seven or nine to \(d_I\). In the latter case use just the majority-sign perturbation. Every determinant term must use it exactly once. The reader compares this computation with direct multiplication, then sums all 113,236 orbits. The [exact fractions](receipts/36_moments.json) give
\[
    \mu=0.36344506735\ldots,\quad w=0.00807084011\ldots,\quad
    (3w-d)/w=0.95693530309\ldots .
\]
In particular \(d>0\). The stable factor has six simultaneous directions by the primitive norm argument of [the rotation proof](ROTATION.md).

At the level of second characters, adding extra zero-slope lines **before centering** with fraction \(p=d/\mu^2=0.12483124593\ldots\) of the enlarged rank would give precisely a positive multiple of \(Z\). The variance gains \(p(1-p)\mu^2\) as the old centered deficit becomes \((1-p)d\). This is a rank calculation. Adding those lines as an uncoupled direct summand does not give a stable corrected system. Nor does it check the higher characters, which an actual square-zero equality case would have to match.
