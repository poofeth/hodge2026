# The minimum on the 45-degree diamond

Consider any finite irreducible square-zero system of lines on the four slope types in [the diamond construction](DIAMOND.md), with all four types present. Allow a common twist, arbitrary flat parts, arbitrary arrow labels, and matrix loops. Count total multiplicities on the four types as \(n_0,n_a,n_b,n_T\), in that order. Then
\[
             n_a n_b=4 n_0 n_T,\qquad n_0 n_T\ge4 .                  \tag{1}
\]
Consequently the total multiplicity is at least 12, attained at \(2,4,4,2\). In particular the primitive vector \(1,2,2,1\) cannot give square zero even if the orthonormal entry prescription is abandoned. Nonzero curvature at that vector is possible by [the explicit example](receipts/69_diamond.json).

## Turn the four slopes into products

After a common twist the four Hermitian matrices are
\[
                 \operatorname{diag}(-D P_U,-D P_{U^\perp}),
       \qquad U=0,\ \langle(1,0)\rangle,\ \langle(1,1)\rangle,\ \mathbb R^2.
\]
Here \(D>0\) is twice the original scale. Its integrality and evenness follow from the differences, and the indicated common twist is integral because the resulting slopes are. We use the Gaussian coordinates and put \(N=D^2\).

Use the full Poincare transform. Up to the same shift, every line becomes a projectively flat bundle supported on a translate of the subtorus for \(U\oplus U^\perp\). Its rank and slope on its support are
\[
              N/p_U^2,\qquad (1/D)\,I|_{U\oplus U^\perp},
                   \qquad (p_0,p_a,p_b,p_T)=(1,1,2,1).
\]
For a primitive middle vector \(u\), the source line comes from the two quotient rows \(u^t,(u^\perp)^t\) in separate factors, with degrees \(-D/|u|^2\) on both elliptic quotients. All remaining data are flat. Each row is primitive. Changing integral coordinates therefore gives the product of the nondegenerate negative line transform and the transform of a flat line in the remaining directions. The latter is supported at a point. There are two negative directions and two flat ones, giving the common shift by four. The inverse slope on each elliptic quotient is \(p_U/D\) in its own integral coordinates, which gives the displayed formula. The extremes have two negative degrees \(-D,-D\) and the same computation. These are the elementary product and index formulas of [the return proof](RETURN.md).

Put
\[
 A=\begin{pmatrix}1&1\\0&1\end{pmatrix},\qquad
 G=A^t A=\begin{pmatrix}1&1\\1&2\end{pmatrix}.
\]
Pull back by \(D\operatorname{diag}(A,A^{-t})\). The inverse images are products of horizontal or vertical elliptic curves in the two surfaces with coordinates \((x_a,y_a),(x_b,y_b)\). Orientation 0 at one site means vertical and 1 means horizontal. There are \(N^2\) translates for each old support. On each, the polarization pullback splits the bundle into lines. In fact the multiplication factor \(D\) is divisible by each original quotient degree. Twist by the line with matrix
\[
                         -D\operatorname{diag}(G,G^{-1}).
\]
All the new lines on their supports are flat. Each is an external product of flat lines on the two curves, pushed into the product of surfaces. Taking account of every translate and copy, the total dimensions at the four orientations are
\[
                    N^3(n_0,n_a,n_b/4,n_T).                         \tag{2}
\]

The transform preserves compositions and simplicity of the coefficient representation by equivalence. The cover may split the representation. Its deck translates of any one simple subrepresentation span the whole by descent as in [the cube proof](CUBE.md). The same proof applies to sheaves on the displayed supports. Distinct simple factors are Hom-orthogonal, since distinct curves have no degree-zero maps into one another and different flat lines on one curve have no degree-zero maps. An averaged equivariant splitting descends, and pullback on Ext is injective. Thus the pulled representation is semisimple with one orbit of simple types, each repeated a common number \(l\) of times. The common twist changes the deck action on the object to a projective action but does not change this conclusion.

## A simple factor is a product

Take the list of surface factors at each site. Include zero multiplicities on absent pairs so that the vertex labels belong to a Cartesian product. On a surface, different translates of parallel curves are disjoint, and distinct flat lines on the same curve have zero Ext by the product resolution and flat cohomology. Between a horizontal and vertical curve there is a one-dimensional Ext in degree one, from their transverse single intersection. The two return pairings are perfect by Serre duality.

By Künneth, an arrow on the product changes only one site. This includes the decomposition of every matrix loop as a sum of two parts. For each arrow label of one factor, sum its matrix over the unchanged labels at the other factor. Include the one-factor vertex projectors, summed in the same way. The matrices for different sites commute. Indeed the bidegree \((1,1)\) of the square is exactly their ordinary commutator, since the two exterior products have opposite signs and independent label tensors. The pure bidegrees give the local square equations.

On a simple constituent these two commuting matrix algebras act as a tensor product of simple modules. For a direct argument take a simple submodule for the first algebra. Its images under the second span the whole space by joint simplicity. All nonzero images are isomorphic simple modules, so the first algebra acts on identical copies, and the second acts only on their multiplicity space. That action must be simple too. The pair projectors recover the original vertices. The argument includes arbitrary loops, and shows that both one-site systems have square zero.

Each simple tensor has both orientations on each surface. Otherwise its entire deck orbit would omit some orientation, contrary to (2). Let its local total dimensions be \(a_0,a_1\) and \(b_0,b_1\). Deck translations preserve these four totals. Factorization at once gives the first identity of (1).

## Counting deck symmetries

Write the deck group as \(\Gamma_a\times\Gamma_b\), with \(\Gamma_i=E_i[D]^2\) on the corresponding surface and \(|\Gamma_i|=N^2\). Let \(K_a,K_b\) be the stabilizers of the two simple types for ordinary translation on the individual surfaces. Write \(k_i=|K_i|\). The joint stabilizer is their product, since tensor isomorphism is equivalent to the two individual isomorphisms. Hence (2) gives
\[
       n_0=\frac{l N a_0 b_0}{k_a k_b},\qquad
       n_T=\frac{l N a_1 b_1}{k_a k_b}.                              \tag{3}
\]

The original pullback has commuting deck lifts. The negative common twist is invariant up to isomorphism under the deck group and contributes a scalar commutator. Across the two sites this commutator is a **perfect pairing** between \(\Gamma_a\) and \(\Gamma_b\). Indeed the two off-diagonal entries of \(G,G^{-1}\) are \(1,-1\). In real and imaginary residues modulo \(D\), the pairing on each coordinate is the exponential of \(2\pi i\) times
\[
                    \pm (u v'-v u')/D,
\]
with opposite signs on horizontal and vertical coordinates. One can see the formula directly on a line of real integral symmetric matrix \(M\). Use factors of automorphy \(\exp(\pi b^t M b-2\pi i b^t M z)\) for \(z\mapsto z+a+i b\). A lift of translation by \((u+i v)/D\) when \(M\) is divisible by \(D\) uses the extra factor \(\exp(-2\pi i v^t M z/D)\), up to a constant. Commuting two lifts gives the stated alternating form up to a common inversion. This calculation applies to the twisting line on the whole product before restriction to any support.

On one isotypic component, choose isomorphisms of the local simple factors with their translates by their stabilizers. Each deck lift on this component is the indicated local isomorphism tensored with the identity on the other factor and an invertible \(l\)-by-\(l\) matrix. This follows from simplicity and the multiplicity description. The two local isomorphisms on different factors commute under translation. Thus the entire cross commutator on \(K_a\times K_b\) is realized on the \(l\)-space alone.

The matrices for \(K_a\) are simultaneous eigenvectors for conjugation by those for \(K_b\), with characters given by the cross pairing. There are at least \(k_a k_b/N^2\) distinct characters, since the annihilator of \(K_b\) in the full opposite group has order \(N^2/k_b\). Vectors with different characters are linearly independent. We obtain
\[
                           l^2\ge k_a k_b/N^2 .                      \tag{4}
\]
This uses the dimension of an endomorphism space. It does not require the translation matrices within one group to commute.

## The factor two at each site

The stabilizer \(K_a\) acts freely on ordered pairs consisting of one vertical label and one horizontal label. Fixing both curve positions already forces both translation coordinates to be zero. Multiplicities are constant along each orbit. It follows that
\[
                        a_0a_1/k_a
\]
is a positive integer. If it were one, every participating vertex on this surface would have multiplicity one and the stabilizer would be transitive on all such pairs.

Both directions of crossing have to occur by simplicity. By transitivity both occur on every pair. Their product at a fixed vertical vertex is nonzero by perfect duality. All horizontal neighbors contribute the same nonzero number in the same top Ext line. Indeed a stabilizer element taking one pair to another intertwines both arrows, the scalars at the two vertices cancel in their composition, and translation acts trivially on the trace in \(H^2(\mathcal O)\). The trace is an isomorphism on this top Ext by Serre duality. At multiplicity one the loop square on a single elliptic curve in the product surface is zero by its exterior Ext algebra, also immediate from the product of a point and a curve. There is no other contribution to that return. This contradicts square zero over \(\mathbb C\).

We have proved \(a_0a_1/k_a\ge2\), and the identical argument gives \(b_0b_1/k_b\ge2\). Multiplying (3) and using (4) proves (1). Taking arithmetic means of the endpoint pair and the middle pair gives the stated rank minimum.

[Verifier 70](verify_70_minimum.py) computes the restriction of the pairing for all 4,489 pairs of subgroups at level two, tests three levels of the signed cocycle calculation and checks 19,321 combinations of small orbit counts. Removing one coordinate pairing drops the full level-two character count from 16 to four. These finite tests supplement the argument for all \(D\).
