# The seven branches and the first mixed term

One can choose a fixed rank-four determinant in [the normal section argument](JETS.md) for which the obstruction at \(t_0\cdots t_6\) **vanishes**. For instance choose the construction below through total degree thirteen. This gives one matrix on one fourfold, seven unramified analytic hyperplane families and a single full seven-variable jet with the same restrictions through that degree. The jet includes all 1,716 coefficients through degree thirteen invisible to the union of the hyperplanes. We choose the center using this stronger construction. The result need not hold for an arbitrary center in the earlier argument.

There is a uniform assertion behind that choice. Keep exactly the original seven branches. Write \(A=\mathbb C[[t_0,\ldots,t_6]]\), \(D_i=A/(t_i)\), \(A_h=A/\mathfrak m^h\), \(D_{i,h}=D_i/\mathfrak m_i^h\), with \(\mathfrak m,\mathfrak m_i\) their maximal ideals. Put \(D=\prod_i D_i,\ D_h=\prod_i D_{i,h}\). Use the same polarized abelian scheme over \(A\) as in [the descent proof](DESCENT.md). Define
\[
                      S_h=A_h\times_{D_h} D .
\]
This ring retains the whole truncated Taylor series in the seven variables and the seven full branch series, requiring agreement wherever both are defined. At \(h=7\) it is the old ring \(R\). For larger \(h\) the full component contains a nilpotent ideal invisible on the seven branches. Restriction \(S_{h+1}\to S_h\) preserves all the branch series. This map need not be surjective.

**Claim.** There are integral classes \(y_h\in K_0(\mathcal B_{S_h})\), compatible under these restriction maps, with trivial determinant. They have one common central character \(bZ\), with \(b\) a single positive integer independent of \(h\). Each \(y_h\) is on an ordinary scheme containing all the full branches. In particular these are also compatible on the fixed scheme \(\mathcal B_R\), including the complete seven branch families there.

Here and below a class of central character \(bZ\) has rank zero and vanishing other components. Restricting to one fixed family of fourfolds gives rank-eight representatives for \(8+y_h\) and the very same Hilbert polynomial [computed earlier](FIXED.md). Compatibility is asserted for the **classes**. A compatible choice of representative bundles for all \(h\) is a stronger assertion left open.

## A square of limits

For any of these rings \(T\), write \(K(T)\) for the nonconnective algebraic K-theory **spectrum of \(\mathcal B_T\)**, not the K-theory of the base. Use a hat for a homotopy inverse limit, thus
\[
                    \widehat K(A)=\operatorname{holim}_h K(A_h)
\]
and likewise for \(D\). We use an integral homotopy cartesian square
\[
 \begin{matrix}
    \operatorname{holim}_h K(S_h)&\longrightarrow&K(D)\\
         \downarrow &&\downarrow\\
                      \widehat K(A)&\longrightarrow&\widehat K(D).
 \end{matrix}                                                        \tag{1}
\]

Here is a derivation. The ring \(S_h\) is a finite \(A\)-module and is local, by the unit test on the common constant. Its quotient to \(A_h\) has kernel \(J_h=0\times\prod_i\mathfrak m_i^h\). We have \(J_h^n=0\times\prod_i\mathfrak m_i^{hn}\). The finite map from \(D\) is an isomorphism off this closed center. For instance the map \(S_h\to D\) has kernel and cokernel finite dimensional over \(\mathbb C\), and inverting a nonconstant coordinate kills them. These facts give an abstract blow-up square on the abelian schemes for each \(h\). Apply [Kerz, Strunk and Tamme, Theorem A](https://arxiv.org/pdf/1611.08466#page=2). The following square is homotopy cartesian:
\[
 \begin{matrix}
                 K(S_h)&\longrightarrow&K(D)\\
              \downarrow&&\downarrow\\
      \operatorname{holim}_n K(S_h/J_h^n)&\longrightarrow&
                      \operatorname{holim}_n K(D_{hn}).
 \end{matrix}                                                        \tag{2}
\]
Indeed the theorem gives pro-zero homotopy groups for the total fiber of the squares of spectra. A tower with pro-zero homotopy groups has contractible homotopy limit by the Milnor sequence. This uses both limit and derived limit.

Take the homotopy limit over \(h\). The squares commute under restriction because \(J_{h'}\) maps into \(J_h\) when \(h'\ge h\). In both lower corners take the cofinal diagonal \(n=h\). The lower right is \(\widehat K(D)\). The lower left is \(\widehat K(A)\) by two maps of rings
\[
    S_h/J_h^h\longrightarrow A_h,\qquad
    A_{h^2}\longrightarrow S_h/J_h^h .
\]
The second sends the polynomial to its restriction through orders \(h-1\) on the full jet and \(h^2-1\) on the branches. One composite is truncation \(A_{h^2}\to A_h\). For the other composite start at \(S_{h^2}/J_{h^2}^{h^2}\). The full jet already determines each branch through degree \(h^2-1\). The composite is therefore the actual transition to \(S_h/J_h^h\). This proves (1), with the stated restriction maps. In particular Chern character identities alone would not have implied the gluing.

## Matching in the limit, including the derived limit

We first work rationally on the other three corners of (1). The rationalization of \(\widehat K(A)\) agrees with \(\operatorname{holim}_h K(A_h)_{\mathbb Q}\), and the same statement holds for \(D\). To see this, take the fibers over the constant system of the reduced center or centers. The relative groups of nilpotent thickenings are uniquely divisible by [the rigidity argument](FIXED.md). The relative spectra and their limits are already rational. On the constant system rationalization commutes with the limit. The comparison follows by taking the fiber sequences. We do not require this interchange for the upper left corner.

We use a natural weight-two summand of **spectra**, to keep track of a possible \(\lim^1\) term. For a quasi-compact quasi-separated rational scheme the rational motivic splitting of [Elmanto and Morrow, Theorems 4.13 and 4.14](https://arxiv.org/pdf/2309.08463#page=25) gives this summand, with Adams operator \(\psi^2\) acting by 4. The maps commute with pullback. On \(K_0\) of the smooth central fiber this is the codimension-two projection. One can also see agreement with the usual \(K_0\) projection on our classes by pulling back from smooth Grassmannians and projective spaces as in [the descent proof](DESCENT.md). The nilpotent relative summand is the fiber of truncated derived de Rham complexes shifted by three, by [their Theorem 4.10(3)](https://arxiv.org/pdf/2309.08463#page=22). Indeed the two terms satisfying descent for the cdh topology are unchanged under nilpotent thickenings. Taking the difference leaves the relative truncation below two with shift \(2\cdot2-1\). Equivalently this is the relative cyclic weight one formula in the descent proof.

Recall the central class \(c\), the seven ordinary classes \(\alpha_i\) of Adams weight two and the compatible rational full-disk classes \(z_h^*\) of [the fixed class argument](FIXED.md). All have central value \(c\). By the Milnor exact sequence the compatible \(z_h^*\) lift to some \(z\in\pi_0(\widehat K(A)_{\mathbb Q})\) in that weight. Denote by \(\alpha\) the tuple of the \(\alpha_i\). Its image in \(\pi_0(\widehat K(D)_{\mathbb Q})\) may initially differ from the restriction of \(z\). This difference comes from the **relative** group in the same weight over the centers, by exactness and the natural splitting.

For the latter relative spectrum, let \(T=[2]^*\) be multiplication pullback on the abelian scheme. The degree \(i\) homotopy group on the tower is given in the pro category by the relative hypercohomology in degree \(3-i\) of \([\mathcal O\to\Omega^1_{/\mathbb Q}]\). The base disks here are regular. [Morrow's pro HKR theorem](https://arxiv.org/pdf/1310.1900#page=4) replaces the cotangent complex in degree one of the truncation by ordinary differentials in the pro category, as in (2) of the descent proof. With exponent \(j\) denoting eigenvalue \(2^j\), the possible filtered weights are as follows.

| Source in the Milnor sequence for relative \(\pi_0\) | Degree of the relative complex | Exponents, with repetitions |
| --- | ---: | --- |
| \(\lim^1\pi_1\) | 2 | \(0,1,1,1,2,2\) |
| \(\lim\pi_0\) | 3 | \(1,2,2,2,3,3\) |

For degree \(d\), use \(d-1,d,d\) on the absolute complex and the preceding triple \(d-2,d-1,d-1\) on the center in degree \(d-1\). Base differentials give the low exponent in each triple. A polynomial annihilating a pro-system induces zero also on its \(\lim^1\). For a tower of abelian groups this follows, for example, by taking a cofinal subsequence on which each transition followed by that polynomial is zero. Reindexing by one then represents the endomorphism by the zero map.

Multiplying the annihilators of the two parts works even for a nonsplit extension. Thus the polynomial
\[
             U(X)=\frac{(X-1)(X-2)^4(X-4)^5(X-8)^2}{9176764907520}
\]
kills this relative group and satisfies \(U(16)=1\). Now \(U(T)\alpha\) and \(U(T)z\) agree in \(\pi_0(\widehat K(D)_{\mathbb Q})\). They retain the exact central class because \(Tc=16c\). The \(\lim^1\) row is included to avoid having to show it vanishes.

## One integral multiple and one actual determinant

Choose one positive integer clearing both denominators in the ordinary groups \(\pi_0 K(D)\) and \(\pi_0\widehat K(A)\). This is possible by the rationalization comparison. The difference of these integral choices in \(\pi_0\widehat K(D)\) is torsion, since it is zero after rationalization. Multiply once more by its finite order. This gives the single integer \(b\). Exactness for (1) now lifts the matching pair to
\[
                        \pi_0\operatorname{holim}_h K(S_h).
\]
Its images \(x_h\in K_0(\mathcal B_{S_h})\) are compatible, integral and have central character \(bZ\). Set
\[
                    y_h=x_h+[(\det x_h)^{-1}]-[\mathcal O].
\]
This operation is natural under all the restrictions. It corrects the determinant and leaves the central character unchanged since \(c_1(x_h)\) is zero there. This proves the claim.

For concreteness use \(h=14\). Apply the rank reduction of [the fixed-rank argument](FIXED.md) and [the four-column construction](JETS.md) once on \(S_{14}\). This fixes the fourfold, high twist, bundle, sections and central matrix. The projections \(S_{14}\to A_{14},D_i\) agree over \(D_{i,14}\). The resulting full jet and branch jets thus agree through degree thirteen. Approximate each formal branch in the finite type matrix chart preserving that order. The common degree-seven critical value class of [the mixed test](MISSING.md) vanishes for this particular choice because a lift over the entire \(A_{14}\) already exists. The first order right inverse and the primitive pairing of the earlier construction are unchanged in form.

The number fourteen is used to display a finite example before the first square of the hidden monomial. It is not an order bound for smoothness. The construction of the compatible classes works for all \(h\) simultaneously. For fixed cuts the rank-eight representatives exist at every level. To obtain a fixed determinant as above we choose one level. Choosing a new bundle at another level can change the central matrix and its twist. This proof does not pass from the tower of classes to a formal family of bundles.

[Check 111](receipts/111_tower.json) verifies the two truncations, the private powers of the branch ideals, the mixed monomial, a finite model of the square and the normalized polynomial on a triangular extension. Dropping any one root loses the general triangular test. The comparison of spectra uses the cited theorems.
