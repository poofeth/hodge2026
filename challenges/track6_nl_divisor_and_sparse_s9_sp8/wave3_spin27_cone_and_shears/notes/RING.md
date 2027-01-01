# An exact calculation for long coupled rings

The following family uses \(2n\) of the original rank-448 sites, one interaction per pair and one common coordinate that returns to its starting point. It goes beyond [the direct pencil](ANGULAR.md). The interaction matrices have size at most three after symmetry reduction. [Verifier 55](verify_55_ring.py) computes their entries and the answer using integers and fractions.

| Pairs | Remaining variance |
| ---: | ---: |
| 16 | 1.570877937548 |
| 64 | 1.740917102425 |
| 256 | 1.784078253903 |
| 1,024 | 1.794865842246 |

These values are rounded. The [receipt](receipts/55_ring.json) gives rational intervals of width \(10^{-12}\). They remain below the [finite symmetric result](INTEGRAL.md). These are character calculations, without an inference about irreducibility of the systems at these parameters.

## Which matrices are being tested

In the notation of [the six-site comparison](SIX_SITES.md), use \(K=k(U)\), with \(U\) a unitary \(n\) by \(n\) matrix. To construct it, take one extra coordinate numbered zero. Apply, in order for \(j=1,\ldots,n\), the rotation
\[
 B=\begin{pmatrix}c&s\\-s&c\end{pmatrix},\qquad c^2+s^2=1,
\]
on coordinates \(0,j\), with \(0<c<1\). Write the resulting orthogonal matrix as
\(\left(\begin{smallmatrix}d&t\\b&A\end{smallmatrix}\right)\), \(d=c^n\). Set the input on coordinate zero equal to \(\zeta\) times its output. Elimination gives
\[
 U(\zeta)=A+\frac{\zeta}{1-d\zeta} b t .
\]
For \(|z|=1\) use \(U=U(z)\) and mark \(L=bb^\dagger U/(1-d^2)\). In the skew matrix this marks one orthogonal pair. Indeed \(b^\dagger b=1-d^2\), \(b^\dagger A=-dt\), and
\[
 U(\zeta)=U(z)+\left(\frac{\sigma(\zeta)}{\sigma(z)}-1\right)L,
 \qquad \sigma(\zeta)=\frac{\zeta-d}{1-d\zeta}.
\]
On the unit circle \(U(\zeta)\) is unitary by conservation of norm in the original rotation. In the table take \(c=(n-1)/n\) and \(z=(1+i y)/(1-i y)\) with \(y=1091/(1000\sqrt n)\). The entries of \(U(z)\) are Gaussian rational because the only occurrences of \(s\) come in pairs.

## The single-coordinate form

Use \(V=\mathbb C^{16}\), ordered as an eight-space of each sign. Let \(D\) be \(+1,-1\) on the respective summands. Denote the exterior action of a map by \(\Lambda\) and the infinitesimal action by a superscript in brackets. Put
\[
 \phi=(2+\psi+2\,\mathrm{vol})/14,\qquad
 \psi_{A,B}=14\,\epsilon(B,B^c)\,T_{A^c,B}
                    \quad\text{when }|A|+|B|=8 .
\]
Here \(T\) is the normalized site table of [the spinor calculation](SPINOR.md) and \(\epsilon\) is the exterior sorting sign. The middle form has 702 nonzero integer entries, is self-dual and has squared norm 1,848. Define
\[
 R=\langle\phi_{\rm out}|\Lambda(B\otimes I_{16})|\phi_{\rm in}\rangle ,
\]
contracting only the external coordinate, leaving an operator on \(\Lambda V\). Let \(F(\zeta)=F(k(U(\zeta)))\) as in the spinor calculation. With \(\zeta=e^{\rho+i\theta}\) the scalar to differentiate is
\[
 \begin{split}
 P&= e^{-8\rho}|1-d\zeta|^{16}F(\zeta)\\
  &=\sum_{k=0}^{16}(-1)^k e^{i(k-8)\theta}
      \operatorname{tr}_{\Lambda^k V}\left(
              e^{\rho D^{[k]}}(R^n)_{kk}\right).                     \tag{1}
 \end{split}
\]

To see this, in (1) of the spinor calculation take one minor of \(U\) for each plus coordinate and one of \(\bar U\) for each minus coordinate. The signs sorting these into rows and columns are the exterior action signs. More explicitly, sorting all left indices before all right indices gives the sign for crossing between spin coordinates. The sign within a spin coordinate is \((-1)^{l(l-1)/2}\) for a minor of size \(l\). Their product in one eigenspace is \((-1)^{N(N-1)/2}\), with \(N\) the total minor size on that side. The two eigenspaces have even totals congruent modulo eight, so the two signs cancel. The local entries are now \(T_{A^c,B^c}\) on the used sets. Complement the minus sets by the exterior star. This supplies the sorting sign in \(\psi\), changes the minus action to \(\bar U^{-t}=U(1/\bar\zeta)\) and gives the factor \(\det(\bar U)^8\). The latter is \(((\bar\zeta-d)/(1-d\bar\zeta))^8\).

For a single internal coordinate, summing over its absence and presence, with weights \(1,-\zeta\), gives the external minor of \(U(\zeta)\) times \(1-d\zeta\). This is the bordered determinant formula, including the empty minor. Apply this independently to eight plus and eight complemented minus coordinates, with respective parameters \(\zeta,1/\bar\zeta\). Before the sum, composition of the rotations and contraction of the external factors give \(R^n\), since \(\phi\) is even. The determinant prefactors combine with \(\det(\bar U)^8\) to give the scalar on the first line of (1). In particular the phase uses \(k-8\), while the real derivative uses the difference of the two occupied counts.

## Reducing the operator

Use the eight real octonion matrices \(A_i\) from the spinor calculation. Let \(D_i\) have off-diagonal blocks \(A_i,A_i^t\), and let \(D_9=D\). Their products in distinct pairs act infinitesimally as the generators of \(\operatorname{Spin}(9)\). All 36 annihilate \(\psi\), by direct computation. For a subset \(I\) let \(a_I^*\) mean exterior multiplication by the increasing monomial, and \(a_I\) its adjoint. On grade \(k\le8\) set
\[
 \Gamma_j=\sum_{|I|=|J|=j}\langle a_I\psi,a_J\psi\rangle a_I^* a_J,
               \qquad L_\psi=\psi\wedge\, .
\]
Write \(u=\min(k,16-k)\) on any grade. On \(k>8\) use the \(\Gamma_j\) transported from grade \(u\) by star. The blocks of \(196 R\) are
\[
 \begin{split}
   k\to k:\quad &4(c^k+c^{16-k})I+
                \sum_{j=0}^u c^{u+8-2j}s^{2j}\Gamma_j,\\
   k\to k+8:\quad &2s^8(c^k+c^{8-k}) L_\psi,\\
   0\to16:\quad &4s^{16}\,\mathrm{vol}\wedge\, .
 \end{split}                                                        \tag{2}
\]
The reverse blocks are transposes. In the first line choose \(j\) coordinates in each direction to cross between the two copies of \(V\). Moving the two crossed lists past one another contributes \((-1)^{j^2}\), canceling the \(j\) minus signs of the rotation. The remaining two exterior signs are those of the contractions. In the second line either the external eight-vector crosses completely or eight coordinates leave the external volume. The latter case is the complement of the former, using self-duality. The empty and full external terms give the other coefficients. This expansion works also for common occupied entries, where keeping and exchanging both contribute.

Here is how the reader obtains all the needed scalars. In each grade the representation is multiplicity free, as the calculation itself verifies. Use doubled weights. The four commuting generators \(D_{2j-1}D_{2j}\) have all 16 sign patterns as joint weights after dividing by \(i\). They act in adjacent coordinate pairs. In this unitary basis the squared moduli of the nonzero coefficients of \(\psi\) are \(4,16,196\), with counts \(140,56,2\). For a weight space in grade \(k\), the trace of \(\Gamma_j\) is
\[
       \sum_{I\ {\rm at\ that\ weight}}\ \sum_{A}
                        |\psi_A|^2\binom{|I\cap A|}{j}.
\]
This follows by taking the diagonal in the exterior basis. The trace of an equivariant endomorphism on each weight therefore has a character expansion with its scalar on each irreducible as coefficient when multiplicity is one.

For each dominant \(w\), sum these traces at \(w+\delta-g\delta\) against \(\det g\) for signed permutations \(g\), with \(\delta=(7,5,3,1)\). This is coefficient extraction by the [Weyl character formula, Section 25.3](https://math.mit.edu/~etingof/lnlg.pdf#page=112). It suffices to try weights present in the exterior space, since every highest weight is present. Applying the same calculation to the identity gives only zero or one. The dimensions from the Weyl dimension formula sum to the exact binomial coefficient in every grade. The counts of irreducibles through the middle are
\[
                       1,1,2,2,5,5,8,8,14 .
\]
The other grades follow by duality.

Normal ordering \(L_\psi^* L_\psi\) gives \(\sum_j(-1)^j\Gamma_j\). Indeed the indices left uncontracted have size \(j\) on either side, and moving those creators in front contributes \((-1)^{j^2}\). Thus the squared factors on the arrows in (2) are known. Each nonzero one maps to the same highest weight in the other grade, times an isometry. Match the bases along each chain. In the only three-term chain the composite of the two wedge maps is positive on degree zero, since \(\psi\wedge\psi=1848\,\mathrm{vol}\). Consequently all entries needed for the diagonal blocks of \(R^n\) can be computed by a diagonal similarity over the indicated square roots, with no sign choice remaining. The result consists of 45 singletons, 15 pairs and one triple, each with its own multiplicity.

The first derivative in \(\rho\) vanishes because the trace against the vector of the nine \(D_i\) is invariant under rotations. To take the second derivative, use
\[
       \sum_i (D_i^{[k]})^2
                  =9k I-11\binom{k}{2}I+\Gamma_2/44 .
\]
The identity in grade two is checked on every matrix entry. The square of a derivation has only single-coordinate and pair contributions, and summing the two-coordinate contraction over all pairs gives \(\Gamma_2\) in grade \(k\). This proves the formula in higher grades through eight. Complementation gives the other grades. By rotation symmetry the trace for \(D\) is one ninth of this sum.

## Recovering the marked variance

At \(\rho=0\) set \(j=\partial_\theta\log P\), \(h=\partial_\rho^2\log P\), \(r=\partial_\theta^2\log P\). Put
\[
       m=\frac{1-d^2}{|1-dz|^2},\qquad V=15h-r-64-j^2 .
\]
Then for the inverse before doubling,
\[
             w=\frac{V}{10752\,m^2},\qquad
             a=\frac{42(h+r)}{V}-3 .                               \tag{3}
\]
First take the parameter to be the direct multiplier of \(L\) near one, without the feedback denominators. Remove \(e^{8\rho}\) in that parameter. The log radial slope of the unnormalized determinant at the unit circle is eight, by complementation. Its second log derivative is \(F_{pp}/F-56\), which is the common derivative divided by \(F\) because the radial axis is retained, as in [the four-site proof](SPINOR.md). The other diagonal derivative divided by \(F\) is \(r+8+j^2\). Substitution in the centered two-axis formula gives (3) with \(m=1\).

To pass to (1), write \(J=16\operatorname{Im}(dz/(1-dz))\) and \(B_0=\operatorname{Re}(dz/(1-dz)^2)\). Differentiating the fractional linear map and the absolute determinant factor changes the three log derivatives from \(j_0,h_0,r_0\) to
\[
 j=mj_0+J,\qquad
 h=m^2 h_0+mJj_0/8-16B_0,\qquad
 r=m^2 r_0-mJj_0/8+16B_0 .
\]
The radial linear factors in the logarithm have no second derivatives. Since \(256B_0+64+J^2=64m^2\), both \(V\) and \(h+r\) scale by \(m^2\). This proves (3) including its centering correction.

As a separate check, [verifier 51](verify_51_six_sites.py) contracts the 71,435 primary six-site patterns for \(c=3/5,z=i\) using Gaussian integers. [Its mass, weight and variance](receipts/51_six_sites.json) agree exactly with [the ring calculation](receipts/55_ring.json). At this phase the mean correction is nonzero. With one pair and \(z=1\) the ring recovers the original mass \(464/49\) and variance \(5/11\).
