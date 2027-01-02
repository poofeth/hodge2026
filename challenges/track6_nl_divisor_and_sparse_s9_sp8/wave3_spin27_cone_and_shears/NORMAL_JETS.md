# Normal derivatives along an entire six-dimensional branch

In [the integral tower](TOWER.md), one can choose the classes to have an additional property. They extend in the direction normal to each branch to arbitrarily high order **at every point of that formal branch**. One positive integer works for all orders and branches. This note establishes the rational comparison. [The integral gluing](NORMAL_UNION.md) gives the ordinary schemes and rank-five bundles.

Let \(A=\mathbb C[[t_0,\ldots,t_6]]\), \(\mathfrak m=(t_0,\ldots,t_6)\), \(x=t_i\), \(D=A/(x)\) for the selected branch, \(B_n=A/(x^n)\), \(A_n=A/\mathfrak m^n\), \(D_n=D/\mathfrak m^nD\). Thus \(B_n\) retains all tangential coefficients even in the higher normal terms. Write \(K(C)\) for the nonconnective K-theory of the abelian scheme over \(C\). Use
\[
       N=\operatorname{holim}_n K(B_n),\qquad
       \widehat K(A)=\operatorname{holim}_n K(A_n),
       \qquad \widehat K(D)=\operatorname{holim}_n K(D_n).
\]
In the proof all the classes are rational, of Adams weight two. We can rationalize before or after these limits by the nilpotent relative argument of [the tower](TOWER.md). We use \(T=[2]^*\), including on the relative groups.

Retain the rational data just before clearing denominators in the tower proof. They give
\[
  d\in K_0(D)_{\mathbb Q},\qquad z\in\pi_0\widehat K(A)_{\mathbb Q},
    \qquad d|_{\widehat K(D)}=z|_{\widehat K(D)} .                     \tag{1}
\]
Here \(d=U(T)\alpha_i\), with \(\alpha_i\) the branch class, and \(z\) has also been projected by \(U(T)\), where
\[
            U(t)=\frac{(t-1)(t-2)^4(t-4)^5(t-8)^2}{9176764907520}.
\]
The central value is the distinguished class \(c\) with \(Tc=16c\) and second character \(Z\).

**There is \(v\in\pi_0 N_{\mathbb Q}\) restricting to these same \(d,z\)** under \(B_n\to D\) and \(B_n\to A_n\). In particular this result does not merely reproduce the central character on a sequence of infinitesimal neighborhoods.

## Multiplication weights and ambiguity

For a local base here, on ordinary \(K_0\) of the abelian scheme,
\[
                      \prod_{s=0}^{32}(T-2^s)=0 .                    \tag{2}
\]
Indeed multiplication pullback is Fourier conjugate to pushforward by the dual multiplication. This follows from base change and the biextension formula for the Poincare line as in [the interpolation proof](SMALL_PUSH.md), applying the same formula on the dual and inverting. For each class \(y\), the function \(a\mapsto[a]^* y\) for positive integers \(a\) is therefore a polynomial sequence of degree at most 32, in the binomial basis. To see this, expand the \(a\)-th power of the Poincare line about 1 before the pushforward. Its difference from 1 has 33rd power zero there by the relative Koszul identity on the product. On binomial polynomials the substitution \(a\mapsto 2a\) is triangular with diagonal \(1,2,\ldots,2^{32}\) in successive powers of two. Apply its annihilating polynomial and evaluate at \(a=1\). This proof works with integer classes too. Rationally the roots are distinct.

Consequently \(d\) is killed by
\[
                         Q(t)=\prod_{s=4}^{32}(t-2^s).
\]
For \(z\), the difference \((T-16)\) applied to its precursor before \(U(T)\) belongs to the image of the relative limit over the center and is killed by \(U(T)\), including the derived limit, as in [the tower proof](TOWER.md). Hence \(Tz=16z\). In particular \(Q(T)z=0\).

For the normal neighborhoods we have
\[
  U(T)\,\pi_0\!\left(\operatorname{holim}_n K(B_n,D)_{\mathbb Q}^{(2)}
                                                   \right)=0 .         \tag{3}
\]
Here a superscript \((2)\) denotes the natural rational summand of spectra used in the tower. We spell out the argument also for the obstruction degree. On the abelian scheme \(Y_C\) over a base \(C\), let
\[
        J(C)=[\mathcal O_{Y_C}\longrightarrow\Omega^1_{Y_C/\mathbb Q}],
          \qquad J^b(C)=[\mathcal O_{Y_C}\longrightarrow\Omega^1_{Y_C/C}]
\]
in degrees zero and one. In the pro category,
\[
 \{K_j(B_n,D)_{\mathbb Q}^{(2)}\}_n
       \simeq \{\mathbb H^{3-j}(\operatorname{fib}(J(B_n)\to J(D)))\}_n
                 \qquad(j=1,0,-1).                                  \tag{4}
\]
Use the nilpotent comparison and the pro differential computation in [the descent proof](DESCENT.md), this time for the ideal \((x)\). The total space over \(A\) and its divisor over \(D\) are regular, so [Morrow's pro HKR theorem, Theorem 2.1 and the truncated cyclic formula](https://arxiv.org/pdf/1310.1900#page=4) apply. One can work on affine opens and use a finite affine cover for descent. For the constant regular divisor one uses ordinary HKR over \(\mathbb Q\) as in that computation. The relative cyclic weight is one, with the absolute differentials in \(J\). This is an assertion about the system. We do not replace the cotangent complex at one singular thickening by its zeroth cohomology.

For any \(C=B_n,D\), the cohomology in degree \(a\) of \(J(C)\) has a filtration with multiplication weights \(a-1,a,a\), where weight \(w\) means scalar \(2^w\). Indeed the base differentials in degree one have weight \(a-1\), and the two relative terms in cohomology have weight \(a\) by the exterior algebra of invariant forms and structure cohomology on an abelian scheme. The latter are free and commute with base change. The relative de Rham differential between their cohomologies is zero by distinct weights in consecutive degrees. This calculation uses no finiteness for the vector space of absolute base differentials. The projection formula for those terms uses the free structure cohomology.

Thus the six possible weights in (4) with \(a=3-j\) are
\[
                           a-2,a-1,a-1,\ a-1,a,a .
\]
For \(j=1,0\) these are exactly the two rows in the tower proof. Multiplying the corresponding annihilators proves (3) by the Milnor sequence, since annihilation in the pro category implies annihilation on both limits and first derived limits. In particular (3) has the same multiplicities as for the full point jets.

## The normal obstruction

The boundary of \(d\) in \(\{K_{-1}(B_n,D)_{\mathbb Q}^{(2)}\}\) is a compatible system. It is killed by \(Q(T)\). By (4) it suffices to detect its image in
\[
                         \{\mathbb H^4(J^b(B_n))\}_n .                \tag{5}
\]
Indeed the kernel of this detection uses only the three weights \(2,3,3\) from \(\mathbb H^3(J(D))\) and weight 3 from the base differentials on \(B_n\). Its annihilator is relatively prime to \(Q\). This is why the absolute differentials have not been dropped before checking the weights.

Under \(B_n\to A_n,\ D\to D_n\) the boundary maps to zero at **every** stage. By (1) the image of \(d\) on \(D_n\) is the restriction of the \(A_n\) class. The comparison with the corresponding system for \((A_n,D_n)\) commutes. This uses naturality of the map from the derived truncated differentials to the ordinary ones and the pro isomorphisms for each regular ambient ring. Thus the compatible image in (5) is zero on the point jets.

For each \(C\) in question the groups in (5) are finite free over \(C\), by the two exterior powers in equation (4) of [the descent proof](DESCENT.md). They fit naturally between free modules of ranks 8960 and 1820 and commute with base change. In particular the limits for \(B_n\) and \(A_n\) are both the same free module over \(A\), since
\[
                     A\simeq\lim_n A/(x^n)
                          \ \longrightarrow\ \lim_n A/\mathfrak m^n
\]
is the identity under the natural identifications. Equivalently a coefficient of \(x^j t^\beta\) is detected at every total order \(n>j+|\beta|\). Hence the image in (5) is zero in the limit. A compatible system is a map from a constant pro-group, so the coprime kernel test gives vanishing of the original boundary at every order. This detects the obstruction all along the branch, not only its value at the origin.

## Agreement in the two limits

There are now rational lifts of \(d\) in Adams weight two at every normal order, by exactness of the relative sequence. To choose them compatibly, take the rational polynomial projector onto the roots \(2^s,\ 4\le s\le32\), using (2). Uniqueness is only needed after restricting from high orders. At any fixed target order, restrict projected lifts from sufficiently high orders. Differences before restriction come from the relative group in (4) for \(j=0\), killed in the pro category by \(U(T)\). Therefore after restriction they are killed by both \(U(T)\) and \(Q(T)\), and coincide. This gives a canonical compatible high-weight system. Only the latter pro argument is required here.

By the Milnor sequence it lifts to \(\pi_0 N_{\mathbb Q}\) in Adams weight two. Call one lift \(v'\). Its restriction to \(D\) is \(d\). Take a rational polynomial \(V(t)\) divisible by \(U(t)\) and congruent to 1 modulo \(Q(t)\), possible by coprimality. The difference of the restriction of \(v'\) to \(\widehat K(A)\) and \(z\) is in the image of the relative limit over the center, hence killed by \(U(T)\). It follows that \(v=V(T)v'\) has exactly the two images (1). This includes the \(\lim^1\) ambiguity on the full disk. The same argument using (3) shows independence of \(V(T)v'\) from the chosen lift of \(d\) to the normal limit when \(V\) is fixed.

[Check 187](receipts/187_normal_jets.json) verifies the polynomial decompositions, the boundary weights, the finite differences on the binomial basis, and the distinction between truncating at the center and retaining the entire branch. [The next step](NORMAL_UNION.md) makes the comparison integral simultaneously for all seven branches.
