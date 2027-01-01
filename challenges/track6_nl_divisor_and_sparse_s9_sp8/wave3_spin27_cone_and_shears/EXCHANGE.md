# Matching central plane lists on different period slices

Here is a way to combine constructions that use different sets of rational planes. It avoids the requirement that every slice use the same coordinate frame. The algebraic step is an exact identity on three vectors. The geometric step uses [the curve construction](COORDINATES.md) on a larger polarized torus. The two steps together will allow more than three coordinates to vary.

## Two free rational vector spaces

Write \(V=\mathbb Q(i)^{16}\). We use finite sums only. The ray space \(R\) has a symbol \([x]\) for each vector with \([a x]=|a|^2[x]\), including \([0]=0\), and no further relations. The plane space \(P\) is defined the same way for decomposable bivectors. Equivalently each Gaussian plane has a basis symbol of mass one, and \([x\wedge y]\) has mass \(|x\wedge y|^2\) there. Set
\[
 E[x]=xx^\dagger,\quad \Omega[p]=pp^\dagger,\qquad
 B([x],[y])=[x\wedge y],\qquad N=\ker E.
\]
The symmetric bilinear map \(B\) satisfies
\[
 \Omega B(r,s)=\Lambda^2(E r+E s)-\Lambda^2(E r)-\Lambda^2(E s).
                                                               \tag{1}
\]
Here \(\Lambda^2 M\) is the matrix of second minors. Check (1) on two rank-one matrices and polarize. In particular \(\Omega B(r,r)=2\Lambda^2(E r)\).

The crucial equality is
\[
                    \boxed{\ker\Omega=\operatorname{span} B(N,N).}       \tag{2}
\]
Both entries of every correction can have zero moment.

## Four products prove the exchange

For three arbitrary vectors \(x,y,z\), put
\[
 \begin{split}
 n(x,y)&=[x+y]+[x-y]-2[x]-2[y]\in N,\\
 D(x;y,z)&=B([x],n(y,z)),\\
 K(x,y,z)&=B\big(n(x,y),n(x,z)-n(y,z)\big).
 \end{split}
\]
Direct expansion gives
\[
                   K(x,y,z)=2D(x;y,z)-2D(y;x,z).
\]
For example, the four terms using two sums or differences on the first product are, up to overall signs, the four sign choices on the three bivectors \(x\wedge y,x\wedge z,y\wedge z\) modulo simultaneous negation. The other product gives the same four terms. Collecting the rest proves the identity.

Thus modulo the right hand side of (2) the defect \(D\) is symmetric in all three places. It scales by four on doubling the first input, hence by sixteen on doubling the other two. But their simultaneous doubling scales it by four. More explicitly,
\[
 \begin{split}
 24D(x;y,z)={}&16K(x,y,z)-4K(x,2y,z)\\
                 &+4K(x,z,2y)-K(x,2z,2y).
 \end{split}                                                            \tag{3}
\]
This is the whole exchange identity. [Check 93](receipts/93_exchange.json) tests the coefficients on the free plane space itself, before taking the integration tensor. It includes dependent inputs, a sign error that fails on all 115 nonzero Gaussian test defects, and a positive completion using eight product lists.

To finish the proof, let \(f\) be a rational functional on \(P\) killing the products in (2). By (3), \(F(x,y)=f([x\wedge y])\) obeys the parallelogram law in each variable. Polarization by \((F(x+y,z)-F(x-y,z))/4\) gives a symmetric bilinear form in \(x,y\) over \(\mathbb Q\) for fixed \(z\). Indeed splitting the numerator with the parallelogram law gives the midpoint identity and the expression is odd and zero at the origin. Invariance under multiplication by \(i\) makes the corresponding quadratic form Hermitian. Doing this in both variables gives a polynomial with one entry each from \(x,\bar x,y,\bar y\).

The identity \(F(x,y+a x)=F(x,y)\) makes the coefficients alternating in the two unbarred positions and separately in the two barred positions. To see this take the coefficients of \(a,\bar a\) separately. Polynomial identities on Gaussian rationals are identities in independent real and imaginary coordinates, so these coefficient comparisons are valid. The output is rational and real, hence the coefficients give a Hermitian form on \(\Lambda^2 V\). In particular \(f\) factors through \(\Omega\). Every functional killing the right side of (2) therefore kills the left side. Extending a basis proves (2) over the rationals. This also shows that \(\Omega\) maps onto all Gaussian Hermitian matrices on the exterior square, since no nonzero such form vanishes on all \(x\wedge y\).

There is a finite algorithm if only the matrix of a prescribed difference is available. Enumerate Gaussian triples, form (3) and rational linear combinations of the resulting plane columns, and solve for the given difference. The preceding proof with just the defects as relations shows that their span already equals the kernel. A direct reduction instead polarizes each input with respect to a fixed Gaussian basis, then uses the shear identity to alternate. No compactness or passage to infinitely many copies is needed for a given finite list.

## What the product of two positive lists realizes

Use a subspace \(S\) of symmetric period matrices \(A:\bar V\to V\) in the linear graph chart. Let
\[
     K_S=\{H=H^\dagger\in M_{16}(\mathbb Q(i)):\ 
                     H A=A\bar H\text{ for every }A\in S\}.
\]
For a positive rational list \(r\) of rays whose moment lies in \(K_S\) and is positive definite, write, after common integer scaling,
\[
                  E r=XX^\dagger=H
\]
with Gaussian integral columns \(x_i\). Repeat columns to absorb integer coefficients. Scaling the list only scales the plane multiplicities below. Use an independent list \(s\) with the same properties and matrix \(Y\).

There is a family of bundles over this slice, allowing a finite ramified cover, with the following split central fiber. For every nonzero plane \(U=\langle x_i,y_j\rangle\), give the common line \(M_U\) of [the coordinate construction](COORDINATES.md) multiplicity proportional to
\[
                  |x_i\wedge y_j|^2 .
\]
The proportionality factor is the same for all pairs. It can be cleared by a common repetition. The slope scale in \(M_U\) can be any sufficiently divisible square and can be made common to finitely many constructions.

Here is the argument. On an auxiliary Gaussian torus of dimension the number of columns of \(X\), use the period graph with symmetric matrix
\[
                       A_X=X^\dagger H^{-1} A\bar X .
\]
Symmetry follows from \(H^{-1}A=A\bar H^{-1}\). The identity \(XA_X=A\bar X\) makes the fixed integral map \(X\) holomorphic on these moving tori. The transported graph is small near the origin, so the source has its principal polarization. Apply the same construction to \(Y\). These formulas work also for the entire polarized period chart when both moments are scalar.

On the two auxiliary tori of dimensions \(m,n\), take the complete-intersection curves used in the coordinate construction, using enough distinct torsion translates, and their sheaves with split central values. The local construction \(xy=\tau,\ r^2=\tau\) does not depend on dimension. Take the sum map via \(X,Y\). On the central product of two elliptic components the map has linear part \(D=(x_i,y_j)\) and a torsion translation. Each column pair occurs \((m-1)!(n-1)!\) times. Choose an extra flat torsion character on the product of the source tori which is nontrivial on the connected kernel of every dependent pair. These are finitely many proper conditions on the dual torus. The complement is open dense and torsion points are dense. Torsion sections extend over the local bases.

As in the coordinate construction, tensor by the pullbacks of theta and of the Poincare line of the target and push to the dual target. A dependent pair contributes no cohomology by restriction to the connected kernel. For an independent pair the pullback polarization is \(G=D^\dagger D\), of degree in the section count \(\det G=|x_i\wedge y_j|^2\). The theta pullback is ample and all higher cohomology vanishes for every flat parameter. The central summand is the pullback of the corresponding transform on the dual twofold along \(D^\dagger\), up to torsion twists and translations.

Choose the common multiplication \(k\) so \(kG^{-1}D^\dagger\) is integral for every pair. Then \(kD^\dagger\) factors through the polarization map \(G\). [Mukai's polarization formula](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/BDBEBAC584BE15236C2D62C383A34245/S002776300001922Xa.pdf) splits the transformed bundle after this pullback into \(\det G\) equal lines with curvature represented by
\[
             -k^2\,\overline{D G^{-1}D^\dagger}=-k^2\bar\pi_U .
\]
Increase \(k\) to kill the finitely many torsion twists and make the lines symmetric squares. This proves the assertion with precisely \(B(r,s)\), up to the common integer factor. In particular a change of Gaussian representatives or a change of source dimension does not affect which central line is assigned to a plane.

## Positivity and the common determinant

Suppose finitely many slices \(S_i\) have been specified. For each \(i\) suppose a rational plane list \(p_i\) is realized, up to positive integer scaling and the common line scale, by a split central bundle moving on that slice. The zero list is allowed. Suppose the same tensor \(W_0\) can be written for every \(i\) as
\[
                W_0=\Omega p_i+
                 \sum_l c_{il}\,\Omega B(r_{il},s_{il}),
           \qquad E r_{il},E s_{il}\in K_{S_i},                       \tag{4}
\]
with rational signed lists and coefficients. The products in (4) may be signed. The moving part \(p_i\) has positive multiplicities. This last distinction matters for using a single determinant with a trivial source.

Choose one signed plane list \(\sigma\) with \(\Omega\sigma=W_0\), for instance from the first presentation. Equation (2) adds only products of zero-moment lists to (4) when lifting the equality to the free plane space. Thus
\[
                     \sigma-p_i=\sum_l c_{il} B(r_{il},s_{il})
\]
with the same moment conditions after including the corrections. Choose a positive ray list \(\omega\) giving a scalar moment and containing all the individual rays used on all slices. One can sum the sign changes and coordinate permutations of each required ray. For small rational \(\epsilon>0\) the perturbed lists \(\omega\pm\epsilon r_{il}\) and \(\omega\pm\epsilon s_{il}\) have positive entries and positive definite moments. Both required moments are in the appropriate \(K_{S_i}\). Use
\[
 \begin{split}
 &B(\omega+\epsilon r,\omega\pm\epsilon s)+
   B(\omega-\epsilon r,\omega\mp\epsilon s)\\
 &\hspace{35mm}=2 B(\omega,\omega)\pm2\epsilon^2 B(r,s).
 \end{split}
\]
Taking a common sufficiently large rational \(M\) now realizes
\[
                           \sigma+M B(\omega,\omega)                    \tag{5}
\]
by \(p_i\) plus positive products on every slice. Fill any unused polar amount on a slice with the unperturbed product. Clear all denominators, factorials and degree scales by common multiples. The central lines with their multiplicities are identical for all slices. The added tensor is purely polar by (1).

For the determinant use the twists and four-column quotient of [the coordinate construction](COORDINATES.md). If \(W_0=pI+vT(Z)\) with \(v\ne0\), (5) only changes the coefficient of \(I\). The sum of the vector projectors is scalar, since contracting each exterior projector over one slot gives its vector projector and the contraction of \(T(Z)\) is scalar. For the latter use its diagonal expansion in unitary skew axes, each of which contracts to a scalar. The second character therefore gives the same nonzero primitive sign and the same determinant calculation after the new positive scalings. A different finite choice of slices can require a different central determinant.

The common-list argument also works if the given local lifts are over other pointed families mapping onto neighborhoods as germs. One takes their products over the period base with the finite ramified covers of the curve constructions. The geometric conclusions only require that points approaching the origin have lifts approaching the chosen center.
