# A 45-degree flag diamond with all two-step products canceled

There is an irreducible square-zero system on the slopes
\[
    S_0=-I,\qquad S_a=Z,\qquad S_b=X,\qquad S_1=I
\]
in two spatial dimensions, of line multiplicities **\(2,4,4,2\)**. Here \(X\) exchanges the coordinates and \(Z=\operatorname{diag}(1,-1)\) denotes the matrix in a Pauli word. The middle subspaces are the lines through \((1,0)\) and \((1,1)\). We use the usual \(H\otimes S\) slopes on \(E_i^4\), with \(H=\operatorname{diag}(1,-1)\). The uncentered scale is 4, and scale 36 allows the common shift to zero first character. The same construction with **\(1,2,2,1\)** gives irreducible arrows with a nonzero prescribed diagonal curvature for \(C=Z-X\). The crossed products cancel there too.

This tests a proposed repair of [the flag arrows](ARROWS.md). The [Wave 2l bound, Section 2.2](../../../docs/WAVE2L_CONNECTED_338_ALLCHERN_EIGHTFOLD_AND_NONPRODUCT_FLAG_MONOGAMY.md) treats the orthonormal lists per edge entry in that model. In its minimal diamond the two end multiplicities are also fixed at one. The square-zero construction here changes both the multiplicity choice and the construction of the labels. It uses the same surface arrows along opposite edges before transformation. The result shows why one cannot extend the lower bound to **all** adjacent arrows on nonorthogonal flags.

## Why there is no direct degree-one jump

For the unshifted flag lines the difference from \(U\) to \(W\supset U\) of dimension two higher has spatial rank two, hence complex rank four and index two off its kernel. It has no degree-one cohomology, even with a flat twist. This follows by splitting off the kernel on an isogeny and using the nondegenerate line calculation. The same argument applies to simple projectively flat summands with these slopes by splitting on a cover. Thus one cannot add a degree-one arrow between those endpoints. The two-step product to be canceled is in degree two. A derived shift changes the problem and does not supply such an arrow on the prescribed direct sum of bundles. Also the Atiyah evaluation of this direct sum is diagonal. A new off-diagonal term cannot be obtained just by changing the period coefficient.

Here the cancellation uses two paths for each pair of distinct opposite vertices. In particular the two-step product across the two levels cancels together with the equal-dimension products.

## A Gaussian change of lattice before the transform

Use coordinates \(x,y\) on two copies of \(E_i^2\), all columns. For a Gaussian integral matrix \(N\) let \(L(N)\) be the normalized Poincare line with Hermitian matrix
\[
                  M(N)=\begin{pmatrix}0&N^\dagger\\N&0\end{pmatrix}.
\]
It is obtained by the pairing of \(Nx\) with \(y\), choosing the sign of the kernel once. These lines add under tensor product. Use
\[
 \begin{split}
  D&=\begin{pmatrix}-1&1\\1&-1-2i\end{pmatrix},\qquad
  L=\begin{pmatrix}1&-1\\0&\lambda\end{pmatrix},
        \qquad \lambda=1+i\ \text{or}\ 2,\\
  F_{jk}&=D+2\operatorname{diag}(j,k),\qquad
  N_{jk}=F_{jk} L^{-1},\qquad j,k\in\{0,1\}.
 \end{split}                                                        \tag{1}
\]
All four \(N\) are integral. The order is \(00,10,01,11\). Changing one bit adds or subtracts a line from the corresponding surface map
\[
              \pi_a=(\lambda x_1+x_2,y_1),\qquad
              \pi_b=(x_2,y_2).
\]
These are surjective with connected kernels. The combined map is an isogeny. The surface coefficient in either difference is \(\delta=2/\lambda\). The opposite Ext spaces on this surface have degree one and dimension \(|\delta|^2\), by the nondegenerate index-one formula. Their product is the perfect pairing into the scalar top form, with opposite sign in the reversed order.

With \(\lambda=1+i\), choose a nonzero forward vector and a nonzero reverse vector in its annihilator on each surface. We impose one more open condition below. Use the tensor sum of the two odd operators, pulled to the common domain of the maps, and twist by the line of \(N_{00}\). Each single-site return is zero. The crossed products vanish because the two orders have the same class with opposite exterior signs. Pullback preserves these identities, as well as nonzero classes by trace for the combined isogeny. The coefficient representation is irreducible since each vertex is a line and both arrows of every edge occur.

With \(\lambda=2\) the two spaces per surface have dimension one. Take nonzero arrows in both directions. There are still no crossed products in the square. We use the nonzero returns below.

## The four transformed slopes

Apply the common full Poincare transform. All indices in (1) are two, and the rank at each vertex is \(|\det N_{jk}|^2\). The slopes are \(-M(N_{jk})^{-1}\). These conclusions use the same index and polarization formulas as in [the return proof](RETURN.md). Each transform of a line is simple. Define
\[
 \beta=(1-i)/2,\quad R=\begin{pmatrix}1&\beta\\0&\beta\end{pmatrix},
 \qquad B=D R^t,\quad \gamma=(-1+i)/2,\quad
 A=(L^\dagger)^{-1}\bar B,\quad Y=\gamma B .
\]
Pull back by \(\operatorname{diag}(2A,2Y)\). These are Gaussian integral matrices. They factor the four polarization maps simultaneously, since \(2N^{-1}Y\) and \(2(N^{-1})^\dagger A\) are integral in each case. Each resulting vertex is therefore a sum of identical lines. The lower-left block of its slope is
\[
                     -4\bar\gamma\,\overline{B^t F_{jk}^{-1} B}.
\]
Subtract its integral value at \(00\) and \(2I\). [Verifier 69](verify_69_diamond.py) verifies that the result is \(2S_{jk}\) for all four labels. The final pullback by \(\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)\otimes I_2\) gives precisely \(4H\otimes S_{jk}\). The two rank vectors are \(2(1,2,2,1)\) and \((1,2,2,1)\). In either case the mean of the \(S\) matrices is \(\mu=(Z+X)/3\). Multiplication by three followed by the common integral twist gives \(36H\otimes(S_{jk}-\mu)\). These are hyperholomorphic lines of degree zero. Only the final slopes need be in this real chart.

## Irreducibility after splitting

We detail this point because a common rank factor of two by itself would not prove the claimed multiplicities on one irreducible system.

If pulling back the transformed simple coefficient system splits it, the deck argument in [the cube proof](CUBE.md) supplies a nonzero intertwiner to a nontrivial flat torsion twist. Briefly, deck translates of a simple subrepresentation span the full system by descent. It is therefore semisimple, and a proper subrepresentation gives a nonscalar projector. Decomposing the endomorphisms under the finite deck group, only the scalars are invariant by the original irreducibility. A nontrivial character gives the stated intertwiner by projection formula. Since the two coefficient systems downstairs are irreducible it must be an isomorphism. Common twists after pulling back have no effect on this argument.

Undo the Poincare transform. Such a twist becomes translation by a nonzero \(p\) of the original torus. Each line in (1) must be preserved because the slopes are different. In particular \(\pi_a(p),\pi_b(p)\) are in the polarization kernels of the two surface differences. Indeed pullback on flat lines by either individual map is injective by the connected kernel, or by its section. Preservation of the arrows requires that each chosen forward vector be preserved up to a scalar by the resulting projective translation.

For \(\lambda=1+i\) a nonzero element of either kernel has order two and acts nonscalarly on the two-dimensional degree-one space. To see this, lift its action to the difference line and normalize the lift to order two by a scalar. Descent to the free quotient by this translation writes the two eigenspaces as cohomology of the descended line and its flat sign twist. Both are concentrated in degree one, and both have dimension one by the degree-two cover and the identical Euler characteristic of the two twists. Hence we can choose the forward vector outside all these finitely many eigenlines. For \(\lambda=2\) the surface polarization kernel is already trivial.

Thus both \(\pi_a(p)\) and \(\pi_b(p)\) vanish. This gives \(y=0,\ x_2=0,\ \lambda x_1=0\). The first column of \(N_{00}\) is \((-1,1)^t\), so preservation of the common starting line also gives \(x_1=0\). This contradiction proves irreducibility through all the stated covers.

## The curved case

Choose the two nonzero surface pairings with opposite signs and equal magnitude. At \(00\) their two coefficients can be normalized to \(-4,4\), with each sign reversed after changing its own bit. The mixed classes at every vertex are the pullbacks of the two scalar surface forms. The transport of the form from surface \(a\) or \(b\) under the common transform and first pullback is, up to a common scalar, the mixed matrix
\[
      u_\ell u_\ell^\dagger,\qquad u_\ell=B^t F_{jk}^{-1}e_\ell
       \qquad(\ell=1,2).
\]
Indeed its two antiholomorphic factors have columns \(\bar\lambda (L^\dagger)^{-1}e_\ell\) and \(e_\ell\) in the two groups. As in [the inverse calculation](RETURN.md) the transform acts on them by the inverse slope and the pullback by the adjoint. The two new columns in exchanged groups are proportional to \(\bar\gamma\bar\lambda\,\bar u_\ell\) and \(u_\ell\), with a common normalization. The displayed matrices are real symmetric. The final change of rows multiplies the mixed alternating form by a common determinant.

The exact signed sums in the four positions are
\[
       -2C,\quad 2I,\quad -2I,\quad 2C,\qquad C=Z-X .
\]
These are the anticommutators \(\{C,S_{jk}-\mu\}\), since \(\{C,\mu\}=0\). A common nonzero scalar is absorbed in the arrows. This yields the curved equation with a nonzero parameter on the primitive rank vector. It does not give a square-zero arrow system at these smaller multiplicities.

The [receipt](receipts/69_diamond.json) also checks a sign fault producing four mixed failures, a wrong reverse pairing and the failure of integral centering at the smaller scale. In the centered axial norm calculation the sum with weights \(1,2,2,1\) vanishes on \(Z-X\) and equals \(64/3\) on \(Z+X\). This is a local model for two-step cancellation. Its character and the product nature of its construction preclude using it alone as the seven-direction solution.
