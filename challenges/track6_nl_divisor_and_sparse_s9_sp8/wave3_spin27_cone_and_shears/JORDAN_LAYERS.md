# Finite jets for complexes

The [single-ray test](FINITE_RAY.md) has a version for complexes, even when the multiplicity differential changes rank along the jet. A sufficient jet length is linear in the number of surviving stable factors at the center. In particular one does not need a bound on the dimensions of any Ext groups.

Use \(R_h=\mathbb C[t]/t^h\), the direction \(A\), obstruction \(o\) and stable types \(D_i\) of that proof. Take free graded multiplicity spaces \(V_i^\bullet\) over \(R_h\). Use total degree in the Ext algebra with these coefficients, with the Koszul sign when passing a coefficient across a form. Let
\[
            x=\delta+\beta+x_2+\cdots,\qquad x^2=-t o                  \tag{1}
\]
have total degree one. The terms on the left in the first formula have Ext degrees \(0,1,2,\ldots\). The right side in the second formula acts as the identity on each graded multiplicity space times the corresponding \(-t o(D_i)\). Since the degree-zero Hom spaces are just scalars on each type, \(\delta\) is an ordinary cochain differential for each \(i\).

Let \(n_j\) be the sum over \(i\) of the dimensions of \(H^j(V_i^\bullet/t,\delta(0))\). Suppose some nonflat type \(D_i\) has nonzero alternating multiplicity. Then
\[
                  \boxed{\quad h>\sum_{j:n_j>0}(2n_j-1)\quad}          \tag{2}
\]
suffices to get a stable hyperholomorphic bundle of nonzero full seven-direction second character on the Gaussian fiber. More precisely an exact curved solution occurs on a sublist of the stable factors from a single degree. For an ordinary bundle the [free proof](FINITE_RAY.md) has a better bound.

## The module calculation

Take any system of finite length multiplicity modules \(M_i\) over \(R_h\) with \(R_h\)-linear arrow coefficients \(b\) satisfying
\[
                                b^2=-t o .                           \tag{3}
\]
Let \(n\) be the total number of Jordan blocks of \(t\) on these spaces. The blocks have lengths between 1 and \(h\). We prove the following dichotomy when \(n>0\).

* Either an exact curved solution occurs on a sublist of the types, using no more than their respective numbers of blocks and including a nonflat type,
* or \(t^{2n-1}M_i=0\) for every nonflat \(D_i\).

Here and in (3) equality is coefficientwise in the actual Ext algebra. Choosing bases in Ext just specifies which maps must preserve a subspace.

### A gap in lengths

Suppose length \(d\ge1\) does not occur. Take the long blocks of lengths \(>d\). A module map from a block of length \(l\) to one of length \(m\) has coefficient divisible by \(t^{\max(0,m-l)}\) in cyclic bases. Thus on the long blocks alone we can reduce the equation modulo \(t^2\). Every length there is at least two, and every product passing through a short block has a return from short to long divisible by \(t^2\). The resulting free list \(U\) with one slot per long block satisfies
\[
                   \theta(U)=0,\qquad \mathcal Q(o|_U)=0              \tag{4}
\]
by the trace of the first-order equation as in [the free proof](FINITE_RAY.md). This reasoning uses neither a splitting of representations nor compatibility of the chosen cyclic bases with the arrows.

Two representations on long slots are useful. The long slots in \(M/tM\) form a quotient, since short-to-long entries vanish there. The long slots in \(\ker t\) form a subrepresentation, since long-to-short entries vanish on the socle, meaning the vectors killed by \(t\). The slots are counted identically in both statements. In both representations the square is zero.

### Minimizing a weight

Among all submodules \(N\) preserved by every arrow, minimize \(\sum_i\theta_i\dim_{\mathbb C}N_i\), choosing minimum dimension at a tie. Such a minimum exists by finiteness of the dimension vectors. Every nonzero quotient representation of \(N\) by an invariant submodule has strictly negative weight. Every invariant submodule of \(Q=M/N\) has nonnegative weight. Both inherit (3). Each has at most \(n\) blocks, including the bound per type, by injection on the socle for \(N\) and surjection on the top for \(Q\).

If the maximum block length in \(N\) is \(L\), every length from 1 to \(L\) occurs. Otherwise the quotient on the long top slots at a missing length would contradict strict negativity by (4). Thus \(L\le n\), with \(L=0\) for the zero module.

In \(Q\), a missing length below a nonflat block gives the first conclusion. Indeed the long socle slots of \(Q\) have nonnegative weight on all invariant subspaces, total weight zero and vanishing \(\mathcal Q(o)\) by (4). They have square zero. Use the last part of [the free proof](FINITE_RAY.md) to make the curved solution, which includes a nonflat type. If that alternative fails, every nonflat block of \(Q\) has length at most \(n\).

These two bounds give \(t^{2n}M_i=0\) on nonflat types. To save one power, equality of the two length bounds at the same nonflat type would force both \(N,Q\) to have precisely one block of every length 1 through \(n\), with the same type at the top length. The top slot of that longest block gives an invariant quotient of \(N\) of strictly negative weight. Its corresponding socle slot in \(Q\) gives an invariant subspace of nonnegative weight. Here a gap is unnecessary since the longest block is unique. This contradiction proves the dichotomy.

## Back to the complex

The components of (1) in Ext degrees one and two read
\[
   \delta\beta+\beta\delta=0,\qquad
    \beta^2+\delta x_2+x_2\delta=-t o
\]
in total signs. Thus the arrow matrices of \(\beta\) are chain maps on multiplicities, and for each \(j\) they induce (3) on \(M_i^j=H^j(V_i^\bullet,\delta)\). In particular the term with \(x_2\) cannot supply a residual curvature on cohomology.

There are at most \(n_j\) blocks in \(M^j\), with the same bound per type before summing. Indeed cancel unit entries of \(\delta\) by invertible row and column operations. Such a pair splits off because \(\delta^2=0\). The remaining free ranks are exactly the central cohomology dimensions. Submodules and quotients cannot increase the number of blocks, by the same socle and top argument. This also covers cohomology which is zero in the center.

If the first alternative never occurs, fix a nonflat type \(D_i\) with nonzero alternating multiplicity. The scalar \(t^s\) with \(s=\sum_{j:n_j>0}(2n_j-1)\) acts as zero **in the derived category** on \(V_i^\bullet\). In fact the indicated power for degree \(j\) kills \(M_i^j\). For a triangle \(U\to V\to W\), if one scalar kills \(U\) and another kills \(W\), their product kills \(V\). Multiplication on \(V\) by the second factors through \(U\) by exactness, and the first kills this factorization. Apply this to canonical truncations.

The complex is bounded and free, so that endomorphism is null homotopic. Its alternating matrix trace is zero by cancellation of consecutive terms. The trace also equals
\[
                 t^s\sum_j(-1)^j\operatorname{rank}_{R_h} V_i^j .
\]
This cannot vanish when \(h>s\). This proves (2). The trace step is important. Tracing just the ordinary cohomology ranks would not see the lengths or the nonfree modules.

[Check 180](receipts/180_jordan_layers.json) tests the two gap directions, all small length profiles, the saved power and scalar homotopy on complexes with changing ranks. A planted calculation with consecutive lengths gives a nonzero first-order return through a shorter block. A second control keeps \(t\) zero on cohomology but nonzero up to homotopy.
