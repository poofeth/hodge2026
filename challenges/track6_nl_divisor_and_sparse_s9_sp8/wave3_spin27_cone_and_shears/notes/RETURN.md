# Two complementary rank-448 systems and a return to the marked fiber

There are finite systems with higher-rank vertices whose averaged squared projection exceeds
\[
                    \boxed{\,0.9989797076\,}.
\]
The normalized traces tend, up to common scale, to
\[
          (45+a,\ -123-15a,\ 423+27a,\ 15-5a),
          \qquad a=1.79846513594994\ldots .                          \tag{1}
\]
The [last receipt](../receipts/17_return.json) gives the rational number \(a\) and the exact squared projection. This construction is an existence proof. The intermediate arrows solve a curved equation. We give the argument that produces a stable hyperholomorphic bundle back on the Gaussian fiber, as well as a way to have nonzero square-zero arrows there. The strict bound is for actual finite systems. The limiting covariance and the displayed limit of trace rays are not claimed to be realized by one such system.

## The fixed curvature used in the construction

Use the second marking in [the direction calculation](DIRECTIONS.md). Put
\[
 C=3C_1+4C_2+5C_3,\qquad P=C_4,\quad Q=C_5,\qquad
 A=-iH\otimes C .
\]
Here \(C^2=50I_8\), and \(P,Q\) anticommute with \(C\). We use lines whose Hermitian slope matrix is \(H\otimes S\), with \(S\) real symmetric. Denote this class by \(h_S\). For this direction the scalar obstruction is, up to the usual common normalization,
\[
        -F(CS+SC),\qquad F(B)=q^t(J\otimes B)q/2 .
\]
The two automatic lowerings annihilate each such slope. Every slope has degree zero and is quaternionically invariant.

A finite law records each matrix \(S\) with its rank divided by total rank. Allow an overall nonzero common scale on \(S\), kept separate from the law. We will use curved systems
\[
                             b^2=-o_A                                  \tag{2}
\]
with irreducible coefficient matrices and distinct line slopes. Initial and terminal laws are centered by rank. All constructions below before taking limits use rational data up to overall scale. All scalar twists can be done with integral lines after multiplication covers.

Here are the operations we need.

1. A common scalar cover multiplies all slopes by the square of its multiplier and pulls back the arrows. Scaling all slopes in the formula for (2) changes a common scalar on the square. Multiplying all arrows by one complex square root corrects it. A simultaneous sign reversal can also be realized by exchanging the two Gaussian eightfolds. A common twist by \(h_B\) with \(CB+BC=0\) does not change (2).
2. Take the tensor product of independently translated systems with no loops. The sum of their odd arrows satisfies (2) by the graded tensor sign and additivity of the Atiyah class. If different tuples have different line types, the coefficient representation is irreducible. At a given tuple, a change of one component determines the changing factor. Canceling the other lines recovers its arrow matrices tensored with identities. The vertex projectors and sums over unchanged components therefore recover the whole product algebra, since each factor generates the full matrix algebra. The rank law is the sum of independent variables. When making any finite number of repeated copies, we can even keep their total slopes pairwise distinct. For each pair of different tuples avoid the proportionality equation
\[
                  \sum_l n_l^2(S_{i_l}-S_{j_l})=0.
\]
This is a proper algebraic set in the scalar multipliers \(n_l\). Choose positive rational ratios as close as desired to one and clear denominators. This changes the normalized law by arbitrarily little. On a product of complementary coordinate spaces the unperturbed external tensor already has distinct slopes.
3. For an invertible symmetric matrix \(D\) anticommuting with \(C\), use the transformation
\[
          X=S+D,\qquad R=X^{-1},\qquad
          w'_S=\frac{w_S\det(X)^2}{\sum_T w_T\det(T+D)^2}.             \tag{3}
\]
Require every \(X\) invertible at the finite stage. Subtract the new weighted mean from \(R\). This is again a law of systems satisfying (2). In particular the mean subtraction is a permissible twist. The proof follows.

### The inverse transform preserves the equation

Clear denominators, twist by \(h_D\) and take the full Poincare transform. A line with slope \(H\otimes X\) is nondegenerate of index eight. All transformed objects are bundles after the same shift. The rank is \(\det(X)^2\) and the slope is \(-H\otimes X^{-1}\), up to common scalings. Indeed a constant flat twist is harmless, and pullback by the polarization homomorphism of a nondegenerate line gives identical copies of its inverse, by the addition formula for the kernel. This also gives projective flatness by descent. See [Mukai, Theorem 2.2, (3.1) and Proposition 3.11](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/BDBEBAC584BE15236C2D62C383A34245/S002776300001922Xa.pdf/duality-between-dx-and-with-its-application-to-picard-sheaves.pdf). Simplicity and all coefficient and product tests survive the equivalence. The common shift causes no relative sign. A common scale in the input changes all ranks by the same factor. Inversion preserves distinctness and the rank of differences, since \(X^{-1}-Y^{-1}=X^{-1}(Y-X)Y^{-1}\).

The right side in (2) must also be transported. In scalar degree one, the transform sends infinitesimal tensoring by a flat line to infinitesimal translation on the dual torus. Under the product principal identification, a coefficient vector in the \(\bar p\) basis gives the translation vector with the same coordinates up to a common scalar. This follows on each elliptic factor by the differential of its principal polarization. Translation of a bundle of constant central curvature acts by contraction with its slope. One can check on the polarization cover and inject back by trace. Hence the resulting linear map on coefficients is proportional to \(H\otimes X^{-1}\), with a constant independent of the vertex. This matrix is symmetric. Changing from \(\bar p\) to \(q=(J\otimes I)\bar p\) changes only its sign. On the exterior square the congruence therefore sends
\[
       J\otimes(CX+XC)
       \quad\longmapsto\quad
       -J\otimes(X^{-1}C+CX^{-1})
\]
up to a single nonzero scalar, since \(HJH=-J\). This proves (2) after rescaling. The rank-weighted trace of \(b^2\) is zero by graded cyclicity. Since \(F\) is injective on these matrices, the mean of the output anticommutes with \(C\), as required.

To return to line vertices choose a common multiplication cover factoring through every polarization homomorphism, using the adjugates. Each transformed line is then a sum of identical lines. If irreducibility splits upstairs, choose a minimal nonzero invariant coefficient system. Its deck translates span the full system. Indeed their sum is deck-stable and descends with invariant arrows, since a splitting can be averaged and pullback on Ext is injective by trace. Irreducibility downstairs forces the sum to be full. A sum of simple subrepresentations is a direct sum of some of them by adding one whenever its intersection with the preceding sum is zero. Every translate has the same dimensions at each slope. Thus the selected subsystem has exactly the desired rank proportions. Its square still satisfies (2), by taking the invariant diagonal block. There are no loops, as every original nonzero arrow joined different slopes. This is the descent argument of [Wave 2 stability, Section 4](../../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md) in the form needed here.

## The pair and its first inverse

Start with the [Wave 2 subtorus construction](../../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md). To specify the inputs independently, [16](../verify_16_pair.py) includes the 48 matrices \(12T_U=12(2P_U-I_4)\) and the 50 by 50 arrow coefficient matrix at \((u,x,y,z)=(1,3,4,5)\) multiplied by 60. Each endpoint has multiplicity two and the other vertices multiplicity one. Let \(d_U\) be the Gram determinant of the intersection with \(D_4\). The rank is
\[
                m_U\, 2^{4-\dim U} d_U^2/4 .
\]
The reader obtains primitive bases by gcd of minors. It checks the saturated sums for the 228 pairs with two intermediate spaces, the ordinary zero matrix square for different endpoints, and both returning equations (1) of Section 4 of that construction. In the latter checks the form is \(3XI+4ZI+5JJ\). Their difference with coefficient \(-1/2\) gives the required anticommutator up to common scale. The 46 internal vertices are connected with both orientations. Incoming and outgoing matrices at the two ends have full spans. The rank is 448, and the mean is zero. [Receipt 16](../receipts/16_pair.json) gives the ranks separately. Use a common Gaussian isogeny and the preceding descent argument to work with line multiplicities. The transformed bundles split into identical lines on such a cover by the same polarization calculation on the subtorus duals.

Put two copies on complementary index sets, the two values of the last spatial bit. All of \(C_1,C_2,C_3\) preserve these sets. Thus the two block equations give (2) on the entire sixteenfold. In last-bit order the paired variable is
\[
                    S=T_U\otimes e_1e_1^t+T_W\otimes e_2e_2^t .
\]
Use (3) with \(D=sP\) and \(s>1\) rational tending to one. Every finite matrix is invertible since \(S,P\) are orthogonal. At \(s=1\) the rank histogram of \(S+P\) is as follows.

| Rank | 4 | 5 | 6 | 7 | 8 |
|---:|---:|---:|---:|---:|---:|
| Count | 48 | 288 | 736 | 864 | 368 |

For each corner use \(d=\det(12(S+P))\) and \(M=12\operatorname{adj}(12(S+P))\). The unnormalized mass, first matrix moment and second tensor moment have numerators \(d^2,dM,M\otimes M\), respectively. Each is polynomial. With the common scale \(12^{16}\) removed the total mass relative to the original rank is \(464/49\). The mean is \(P/2\). The limiting centered coefficient covariance is diagonal on the 36 real symmetric three-letter Pauli words, with entries
\[
 \frac{11}{464}
 \begin{cases}
    3 & \text{on } I_8,C_1,C_2,C_3,C_4,\\
    5/11 & \text{on } C_5,\\
    1 & \text{on the remaining 30 axes}.
 \end{cases}                                                         \tag{4}
\]
The verifier checks all 1,296 entries. Discarding the rank-seven terms would erase the entire identity-axis variance. In particular one cannot take the finite list of just the 368 invertible corners as this limit.

## The last inverse and the order of limits

Normalize the unit variance of (4) to one. For each fixed \(s>1\), take \(m\) independent copies of the centered output, add them with an overall factor proportional to \(m^{-1/2}\), and use (3) with shift \(3538487 Q/500000\) in the normalized units. Arbitrarily close rational ratios in both the copy scales and the final shift are sufficient. For every finite sum avoid the finitely many roots of the determinant polynomials by such a perturbation. These polynomials have nonzero leading coefficient because \(Q\) is invertible.

The mass, first moment and second moment needed after this inverse are polynomial expectations through degree 16, before dividing by mass. Thus at fixed \(s>1\) we may take \(m\) to infinity by the elementary pairing argument of [the Gaussian limit](LIMIT.md). This replaces the sum by a Gaussian of its actual centered covariance. Next let \(s\) decrease to one in the Gaussian moments, which are polynomials in that covariance. The mass at the final point is strictly positive. This order is important. Higher ordinary moments of the first inverse need not stay bounded as \(s\) decreases.

For the final Gaussian calculation use the [radial heat and Hessian formulas](SHEARS.md), interchanging \(C_3,C_5\) in the ordering so the shift is on \(C_5\). One formal variance increment is \(5/11-1=-6/11\). This is polynomial evaluation only. All actual variances in (4) are positive. For each determinant expectation or derivative, the Wick formula in the six excess variances agrees with the Gaussian integral when the excesses are nonnegative. It therefore agrees polynomially wherever the actual variances are nonnegative. [17](../verify_17_return.py) computes the heat polynomial and the full Hessian readout in fractions. The 35 unshifted normalized variances remain fixed and the last becomes \(a\) in (1), including subtraction of the squared weighted mean. The trace formula of [the four shifts](SHEARS.md) gives (1) and the stated strict threshold, by continuity. In particular \(15-5a>0\). The limiting ray is off target.

## Getting a stable bundle back on the Gaussian torus

The following step concerns each finite approximant separately. No formal or limiting bundle enters its conclusion. We use that \(A\) has the displayed **rational** real form.

First, the [curved lifting argument](../../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md) and [stability proof](../../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md) give a formal family on the polarized graph \(tA,\ t=\delta^2\) with stable geometric generic fiber. The sign of \(t\) can be absorbed into the normalization in (2). Take a level structure near the starting point. Using a large fixed twist and lifted sections gives a point over \(\mathbb C[[\delta]]\) of a finite type relative Quot scheme. The central quotient is locally free. This is the formal existence step on thickenings of a projective family in those proofs.

Here one needs stability at some small rational value of \(t\). Work on the open locus of locally free quotients. Slope stability is open in this flat polarized family, by the relative openness theorem for geometric slope stability, for example [Huybrechts and Lehn, Proposition 2.3.1, as applied in Section 7 of Druel](https://arxiv.org/pdf/1606.09006#page=16). Pull the analytic Quot equations back along the prescribed convergent period disk \(t=\delta^2\). The formal point avoids the closed bad locus generically, so some local equation of that locus has finite order on the formal point. By [analytic Artin approximation](https://arxiv.org/abs/1506.04717) choose a convergent point agreeing through that order and at the center. This applies to finitely many analytic equations in the unknown Quot coordinates with \(\delta\) the independent variable. Hence the bad locus is avoided for all sufficiently small nonzero \(\delta\) on this branch. The marked character is constant on the branch by local topological triviality and naturality. In particular take a positive rational \(t\) sufficiently small, with \(50t^2<1\).

Second, all the characters of the initial system are killed by \(N_A\). This follows from (2) by graded cyclicity against every central Atiyah word as in [the trace identity](TRACE_BOUND.md). Reality supplies the upper block \(-A\). In \(p,q\) coordinates use
\[
 R=\begin{pmatrix}0&-A\\ A&0\end{pmatrix},
 \qquad G_t=1+tR,\qquad R^2=50I .
\]
Then \(G_t\) takes the initial holomorphic subspace to the graph. In \(p,\bar p\) coordinates the off-diagonal blocks of \(R\) are conjugate imaginary multiples of the real symmetric matrix \((J\otimes I)(H\otimes C)\) with opposite signs. In particular \(G_t\) acts rationally on real lattice cohomology. It is a symplectic similitude of factor \(1-50t^2\), verified by the two coefficient identities in [16](../verify_16_pair.py). Furthermore \(G_t/\sqrt{1-50t^2}\) is
\[
               \exp\left(\frac{\operatorname{arctanh}(\sqrt{50}t)}
                                  {\sqrt{50}} R\right)
\]
and fixes every marked character. Clear denominators in \(G_t^{-1}\) on first cohomology. This gives the pullback by a polarized isogeny from the Gaussian torus **to** the moved fiber. It takes the marked second character to a positive scalar multiple of the initial one. The scalar is the square of the polarization multiplier.

The pulled back Hermitian-Einstein connection is polystable. Any stable parallel factor has the same normalized character as the whole. Indeed its deck translates span by stability downstairs and descent. They are all isomorphic up to translation, which is trivial on cohomology, and a subcollection is a direct sum spanning the pullback. Thus the selected stable bundle has \(c_1=0\) and its second character divided by rank lies on the required ray. Both of the first two Chern classes are quaternionically invariant in the original Gaussian metric. The hyperholomorphic criterion applies, as in [the Wave 2 metric proof](../../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md) and [Verbitsky, Theorem 2.5](https://arxiv.org/pdf/alg-geom/9307008#page=9). This finishes the return. The use of the graph and its inverse is local and makes no assertion about density of a single rational period ray.

## A single averaged system and nonzero arrows

A stable bundle already gives a one-vertex irreducible square-zero system of multiplicity one. The following argument realizes the block average by one stable bundle, allowing the same scalar on every summand of the average. It also explains how to include genuine rank-two steps.

Use the chart transfer and the \(1,935,360\) maps from [the chart and orbit calculation](CUBE.md). They are polarized quaternionic similitudes with common factors. Take stable factors after pullback as in the preceding paragraph, so their normalized second characters are the desired orbit elements, up to a common scalar. They are all nonflat.

For clarity, a translated tensor product of this list can be made stable after a further common multiplication cover and choice of stable factors. Here are details to justify that claim for higher-rank vertices.

* Use compact closures of the holonomy groups of the Hermitian-Einstein connections. Pass to a common multiplication cover killing their component groups. Holonomy modulo the identity component factors through the abelian fundamental group, and each component group is finite. The new closure is the identity component, since it has finite index in the old closure and is connected after this restriction. Take irreducible parallel factors, whose holonomy closures are connected images. Their normalized characters are preserved up to the common multiplier by the same deck argument.
* Such a factor has semisimple holonomy Lie algebra. A central part would act by scalars by irreducibility. Its determinant may have flat holonomy, so one can first tensor by a flat line to trivialize the determinant connection. Indeed \(c_1=0\) and the Hermitian-Einstein determinant curvature is harmonic, hence zero. A unitary character of a free abelian lattice has a root of any positive order. Alternatively take the derived algebra throughout, ignoring central scalars. The connected semisimple action is still irreducible. Every simple ideal, complexified in the endomorphism bundle, gives a parallel stable adjoint bundle by the irreducibility of the adjoint representation. It has degree zero, first character zero and rank greater than one. It cannot be flat, since a flat unitary irreducible representation of the torus has rank one.
* Independently translate factors to avoid isomorphic adjoint bundles between different factors. For each pair the locus of isomorphism is closed by upper semicontinuity of Hom and stability. It is proper. Otherwise one of the bundles is homogeneous, meaning isomorphic to all its translates. A simple homogeneous bundle on an abelian variety is a flat line, by the filtration of homogeneous bundles in [Mukai, Section 4](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/BDBEBAC584BE15236C2D62C383A34245/S002776300001922Xa.pdf/duality-between-dx-and-with-its-application-to-picard-sheaves.pdf). In this application one can also see the contradiction by differentiating all translations. The one-dimensional Hom spaces from a fixed simple bundle to its translates give a line bundle locally by base change. A local section of isomorphisms makes every infinitesimal translation class zero. Then all contractions of its Atiyah class vanish, so its Chern character has zero positive-degree part. The slope-zero energy identity gives flatness.
* The joint compact holonomy Lie algebra projects onto the Lie algebra of each factor. Its derived algebra therefore surjects onto each simple ideal. Each such projection uses a single simple summand of the joint algebra and is an isomorphism on it. If two ideals in different factors used the same summand, their projections would be the graph of a Lie algebra isomorphism. Conjugation by every joint holonomy element normalizes that graph. It preserves the individual ideals since the separate closures are connected before removing central scalars. The graph isomorphism would intertwine their adjoint actions and give a parallel isomorphism of the two adjoint bundles. The translations exclude this. Two different ideals of one factor already have independent projections. Consequently the joint derived algebra contains the full product of the simple ideals. Its action on the tensor product is irreducible.

Thus the translated tensor product is stable. Its normalized second character is the sum of the normalized second characters, since the first characters vanish. This gives one stable system with the block average up to positive scale.

For a two-vertex version start before averaging with any returned stable factor \(B\). Pull it back by a large scalar multiplication and again select a stable factor \(B_n\). Take two distinct opposite hyperholomorphic lines \(L^{\pm1}\) from a coordinate surface, with sufficiently large opposite degrees on its two elliptic curves. The two vertices \(B_n\otimes L^{\pm1}\) are stable of slope zero and their normalized first character difference has complex rank two. Take one nonzero arrow in each direction from the surface, paired to zero by Serre duality. This is possible since each degree-one space has dimension greater than one. Tensor the arrows with the identity of \(B_n\). Their images stay nonzero by trace, and both products still vanish. The coefficient representation is irreducible. The first character cancels and the normalized second character is
\[
              n^4 \operatorname{ch}_2(B)/\operatorname{rk}B+c_1(L)^2/2.
\]
Hence the strict threshold persists for large \(n\). The average can also be taken directly on such pairs. Prepare the higher-rank factors and their translations by the preceding holonomy argument, then tensor each with its pair of lines before summing the odd arrows. Generic translations of the lines keep the tuple types distinct. Even after tensoring by the common stable factor it suffices to avoid equality up to flat torsion of order dividing its rank, by determinants. Each transition still injects by trace. The coefficient algebra argument of the first section gives irreducibility. This supplies nonzero arrows in a single system realizing the averaged ray of the perturbed construction. Neither the perturbation nor the limit attains the equality in [the trace bound](TRACE_BOUND.md).
