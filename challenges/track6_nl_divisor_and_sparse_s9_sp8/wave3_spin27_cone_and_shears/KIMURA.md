# Tensor correspondences over the singular intersections

We will join the seven branches over their **whole intersections**. A problem with gluing is that two classes with the desired central character can differ on the intersections. We first build a category in which the ambiguity can be removed. The key point is that the base may be singular and may have nilpotents.

Let \(S\) be the spectrum of a complete noetherian local \(\mathbb C\)-algebra with residue field \(\mathbb C\), and let \(Y/S\) be the given principally polarized abelian scheme of dimension \(g=16\) after a local change of base. Include \(S=\operatorname{Spec}\mathbb C\). All products are over \(S\), and all K-groups in this note are rational groups of perfect complexes.

## The grading and integration

Write \(K_0^{(i)}\) for the \(2^i\) eigenspace of \(\psi^2\). The grading is a direct sum on each power of \(Y\), including over the singular bases. Indeed each element is a finite sum of differences of bundles. After twisting a bundle to make it relatively generated, the bundle and the twist come by pullback from a Grassmannian times a projective space over \(\mathbb C\). On that smooth space the rational Chern character gives the decomposition, so each element is a sum of eigenvectors after pullback. Eigenvalues are distinct. In particular
\[
              K_0^{(1)}(Y^a)=\log(\operatorname{Pic}(Y^a))_{\mathbb Q}
                           \simeq\operatorname{Pic}(Y^a)_{\mathbb Q}.        \tag{1}
\]
Here the log of a line class has its usual finite series. The determinant is its inverse since products of two rank-zero elements have trivial determinant. On a smooth classifying space all degree-one classes have this form, proving surjectivity. The same reasoning gives \(K_0^{(0)}=\mathbb Q\). These schemes are projective over an affine base and have the required resolutions by vector bundles.

For a projection \(p\) dropping \(r\) abelian factors,
\[
                        \psi^2 p_! = 2^{-rg}p_!\psi^2.                      \tag{2}
\]
Here are details to justify this over a singular base. For a regular immersion \(i\) of normal bundle \(M\), one has
\[
             \psi^2 i_!x = i_!(\lambda_1(M^\vee)\psi^2 x),\qquad
             \lambda_1(E)=\sum_j[\Lambda^j E].
\]
For a bundle \(x\) compute the signed difference of the two interchange eigenspaces of the derived tensor square of \(i_*x\). This computes the Adams operation, by a locally free resolution with the graded interchange. The Tor sheaves are \(i_*(x^{\otimes2}\otimes\Lambda^j M^\vee)\). Interchange acts on the exterior factor by \((-1)^j\), as seen from the differences of the two sets of Koszul generators. This cancels the cohomological sign. All these cohomology sheaves and the eigensummands are perfect on the target. The calculation extends by additivity.

For \(q:\mathbb P^N_T\to T\) the formula is
\[
                   \psi^2 q_!x=q_!(2(1+v)^{-N-1}\psi^2 x),
                    \qquad v=[\mathcal O(-1)] .
\]
By the projective bundle formula and the projection formula it suffices to check a polynomial \(f(v)\) with rational coefficients. Write \(z=1-v\). Integration is \([z^N]f(1-z)/(1-z)\), since \(q_!z^k=1\) for \(0\le k\le N\). The right side takes this coefficient after replacing \(f(1-z)\) by \(2f((1-z)^2)/(2-z)^{N+1}\). Equality follows by the residue substitution \(w=z(2-z)\), with \(dw=2(1-z)dz\). By the Euler sequence the factor is \(\lambda_1(\Omega^1_q)^{-1}\). Embed the dropped power into relative projective space. The immersion is regular since both schemes are smooth over the target. Its conormal sequence and the two formulas give (2), as \(\Omega^1_p\) is free of rank \(rg\). Inverting \(\lambda_1\) here is valid by the projective space formula and the conormal sequence.

## The abelian object

Use the symbols \(h(Y^a)(i)\) for \(a\ge0,\ i\in\mathbb Z\), the tensor product given by adding both indices, and morphisms
\[
 \operatorname{Hom}(h(Y^a)(i),h(Y^b)(j))=
                         K_0^{(ag+j-i)}(Y^{a+b}).
\]
Compose by multiplying the two pulled back classes and integrating out the middle factors. Equation (2) gives the grading. The usual correspondence identities follow by flat base change for the projections, projection formula and associativity of the derived tensor product. Exterior products give the tensor product on maps. The diagonal is the identity, and evaluation and coevaluation are diagonal classes with the appropriate twists. In particular the dual of \(h(Y^a)(i)\) is \(h(Y^a)(ag-i)\). Transposed graphs give contravariant maps, since the graph of a map to \(Y^a\) has free normal bundle of rank \(ag\) and hence the required weight by the immersion formula. Graph composition is Tor independent in the extra variables. The unit has endomorphism ring \(\mathbb Q\). Take finite sums and split idempotents. All constructions commute with the stated changes of base by derived base change for the smooth proper projections, including the nonflat changes. At the closed point use the rational Chern character followed by singular cohomology. This gives a symmetric tensor functor to graded cohomology with the graded signs and Tate twists. The relative Todd factor on the closed fiber is one.

The object \(H=h(Y)\) has a commutative and cocommutative Hopf algebra structure. The product \(m\) comes from the diagonal and the coproduct \(\Delta\) from addition. In its endomorphisms
\[
          [n]^*=\sum_{j=0}^{32}n^j\pi_j,\qquad
          \pi_0=[0]^*,\qquad \sum_j\pi_j=1 .                           \tag{3}
\]
To see the degree bound as an identity of correspondences, apply the relative Fourier transform in the input factor of \(Y\times Y\). It carries the transposed graph to the \(n\)-th power of the Poincare line on \(\widehat Y\times Y\), also for \(n=0\). The transform on this product is invertible by base change of the [convolution identity](TRANSFORM_TWISTS.md). The 33rd power of the difference of the line class from 1 vanishes by the [relative Koszul argument](SMALL_PUSH.md), since the closed fiber of this product has dimension 32. Interpolate in rational K-theory and invert. All coefficients have the specified Adams degree by interpolation. The identity \([n]^*[l]^*=[nl]^*\) in two independent integers implies that the \(\pi_j\) are mutually orthogonal idempotents.

Put \(N=(H,\pi_1)\). Then in the category just constructed
\[
        (H,\pi_j)\simeq\operatorname{Sym}^j N \quad(0\le j\le32),
                     \qquad \operatorname{Sym}^{33}N=0.                \tag{4}
\]
Indeed the Hopf maps respect the grading by (3), so \(N\) is primitive, with \(\pi_0\) the unit and counit projector. For convolution \(f*g=m(f\otimes g)\Delta\) the equality \([n+l]^*=([n]^*) * ([l]^*)\) means the convolution of the two multiplication maps on the right. Comparing coefficients gives \(\pi_1^{*j}=j!\pi_j\) with \(\pi_j=0\) above degree 32. Thus the iterated product on the symmetric part and the projected iterated coproduct divided by \(j!\) compose to \(\pi_j\). In the other order the primitive formula gives the average of the permutations on \(N^{\otimes j}\). Only the terms placing exactly one input in each output survive the projections. This proves both assertions, including the vanishing. The symmetric power has the graded signs after realization, so centrally it gives the usual exterior power of \(H^1\).

In particular \(N\) is negative in the sense of Kimura. Tate lines are positive. The category generated by these objects, their duals, sums, tensor products and summands is a Kimura category by the closure properties in [O'Sullivan, Section 4.2](https://arxiv.org/pdf/0908.0626). This use of the abstract category does not require regularity of \(S\). [The next step](NORMALIZED.md) uses the degree-one calculation to fix choices on all tensor powers.

[Check 254](receipts/254_kimura.json) tests projective space integration, the interchange signs, the 33rd power cutoff and the symmetric projector constants. These finite calculations do not decide existence of a new algebraic cycle.
