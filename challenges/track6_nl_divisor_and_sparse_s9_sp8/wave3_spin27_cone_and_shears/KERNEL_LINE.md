# A positive line for special generators as well

Keep the high-twist rank-eight compression of [the persistence argument](PERSISTENCE.md), including the order of choosing its data. This time use **any** two maps of the required ranks. For fixed \(X,D_+,D_-\) and sufficiently large \(a\), every small deformation \(V'\) of \(V\) admits a nonzero map
\[
                         H^p\longrightarrow V',\qquad p\ge4a .         \tag{1}
\]
Here the power \(p\) is uniform in a neighborhood of the central point. We allow the polarized fourfold to deform in the given family. The map is an injection as a sheaf. Its image need not be a subbundle everywhere.

No such nearby bundle of first character zero is slope semistable. If \(V'\otimes H^l\) is generated and the first character is zero, then \(7l\ge p\). Indeed wedge (1) with seven sections of \(V'\otimes H^l\) independent modulo that line at the generic point. This gives a section of \(\det V'\otimes H^{7l-p}\) that is not identically zero. Thus a neighborhood cannot reduce the required generating twist below \(4a/7\) by perturbing the rank-eight representative. This is a restriction on compressions using widely separated powers. It gives no lower bound in terms of the jet order by itself.

We will keep only one top pair of terms. It can move as a complex even if its individual terms cease to lift.

## A diagram of bundles

Write \(D_\pm\) now for their restrictions to \(X\). Take \(H\) very ample and write \((j)\) for its \(j\)-th twist. Fix \(n\) large enough that \(D_+^\vee(n)\) is generated and the positive twists \(D_\pm^\vee(n)\) have no higher cohomology. Choose a subbundle
\[
               D_+\hookrightarrow P=\mathcal O(n)^N
\]
and put \(R=P/D_+\), \(Q=R\oplus D_-\). Both \(P,Q\) have rank \(N\). Choose \(m>n\) so that \(Q^\vee(m)\) is generated with no higher cohomology. All this precedes the choice of \(a\). Put
\[
                    p=5a+n-(N-1)(m-n).
\]
Require \(a\ge(N-1)(m-n)\) and the vanishings below. This suffices for \(p\ge4a\).

Use \(E=E_<\oplus D_+(5a)\) and \(F=F_<\oplus D_-(5a)\) of that compression, so the lower twists have indices from 1 to 4. Recall \(U=E/g\mathcal O^k,\ K=\ker f,\ V=U\oplus K\). Write \(P_*=P(5a)\), \(Q_*=Q(5a)\). Form
\[
 \begin{split}
  T_+&=U\amalg_{D_+(5a)}P_* ,\\
  T_-&=\ker(\mathcal O^h\xrightarrow{f}F\to F_<),\qquad
  T=T_+\oplus T_- .
 \end{split}
\]
The pushout uses the composite from the top summand of \(E\) to \(U\). It is a bundle since the other map from that summand is a locally split injection. There is an exact sequence and a map
\[
              0\to V\to T\to Q_*\to0,\qquad j:P_*\to T .
\]
The first part of the sequence is the extension of \(R(5a)\) by \(U\), the second part the extension of \(D_-(5a)\) by \(K\). The composite \(d:P_*\to Q_*\) is the projection onto \(R(5a)\) followed by its inclusion.

Consider the two complexes
\[
       M=[P_*\xrightarrow{d} Q_*]\ \text{ in degrees }0,1,\qquad
       W=[P_*\xrightarrow{j} T]\ \text{ in degrees }-1,0.
\]
At the center \(M\) is quasi-isomorphic to
\(D_+(5a)\oplus D_-(5a)[-1]\). The complex \(W\) is quasi-isomorphic to
\[
   [\mathcal O^k\longrightarrow E_<]\ \oplus\
   [\mathcal O^h\longrightarrow F_<]                                  \tag{2}
\]
in respective degrees \((-1,0)\) and \((0,1)\). Indeed in the first part of \(W\), cancel \(P_*\) against its presentation in the pushout to get \([D_+(5a)\to U]\). Resolving \(U\) by its two original terms cancels the top summand of \(E\). For the second part use the indicated kernel defining \(T_-\).

## Why the diagram persists over every small deformation

We have
\[
                    \operatorname{Ext}^1(M,W)=
                    \operatorname{Ext}^1(M,P_*)=0 .
\]
For the first equality compute using (2). From a source in degree \(i=0,1\) to a target in degree \(j=-1,0,1\), the sheaf cohomology needed in total degree one is \(1+i-j\le3\). All these Hom bundles are negative twists of fixed bundles by at least \(a\), and dimension four gives vanishing by duality for large \(a\). The second equality uses the two positive-twist vanishings in degrees one and two chosen with \(n\). The triangle \(P_*\to T\to W\) gives
\[
                            \operatorname{Ext}^1(M,T)=0 .              \tag{3}
\]

For precision, lift the diagram as bundles and a map, with \(V\) and \(P_*\) given on the larger base. Use local splittings of \(V\subset T\) over a small extension. Lift block triangular transition matrices of \(T\) using the given transitions of \(V\) on its fixed block. Also lift \(j\) locally. The triple overlap errors of \(T\) vanish on \(V\), hence take values in \(\mathcal Hom(Q_*,T)\). The overlap errors of \(j\) take values in \(\mathcal Hom(P_*,T)\). On a triple overlap their coboundary is the first error composed with \(d\), up to the common sign. Changes of local lifts add the corresponding coboundaries. Thus the obstruction lies in hypercohomology of degree two of
\[
            [\mathcal Hom(Q_*,T)\longrightarrow\mathcal Hom(P_*,T)]
\]
in degrees zero and one, tensored with the small kernel. This group is exactly (3). Hence the diagram lifts. This argument does not require simplicity or any moduli space of complexes.

Here is one way to pass from this lifting calculation to small families. Use a finite type chart with the polarization, cuts and bundle \(V\) given, for instance a framed relative Quot chart after a generating twist. Complete its local ring at the specified point. Lift the diagram successively over its maximal ideal powers by (3). These compatible diagrams are realized over the complete local ring. One can use projective formal existence for the bundles and their maps. Alternatively a sufficiently high fixed generating twist for \(T\) at the center gives compatible bases of sections by vanishing, and a relative Quot point at every level. An affine neighborhood of its central point gives the actual map from the complete local spectrum. Bundle maps are obtained in the same way via relative Hom spaces. Exact subbundle ranks persist by properness. The cohomology vanishing conditions used below hold over that spectrum by semicontinuity. If a section of \(V'(-p)\) exists on every geometric fiber of this completion, its closed existence locus in the original chart contains a neighborhood of the given point. Indeed completion is faithfully flat over the local ring, so the locus contains every irreducible component through the point locally. These arguments also apply after pulling the neighborhood back to the analytic periods.

## The line in the kernel

On a geometric fiber untwist \(d\) by \(5a\), writing it as \(P\to Q'\). The first character of \(Q'\) has the same polar degree as that of \(P\), and their Hilbert polynomials differ. At the center their class difference is \([D_+]-[D_-]\), whose character is \(bZ|_X\). In particular \(\int_X Z\theta^2\ne0\), so the degree-two coefficient in the polynomial difference is nonzero. The polynomials are constant in the family. If the determinant were generically nonzero, its divisor would have degree zero with respect to an ample line, hence be empty. The map would be an isomorphism, contrary to the polynomials. Thus the generic rank \(s'\) is at most \(N-1\).

By generation of \((Q')^\vee(m)\), embed \(Q'\) in a sum of \(\mathcal O(m)\)'s. We obtain a matrix of sections of \(H^{m-n}\) of generic rank \(s'\). Select a nonzero \(s'\)-minor and add a further column. Signed maximal minors on the indicated rows give a nonzero vector in the kernel of the whole matrix. Indeed the remaining row equations are the vanishing enlarged minors. At rank zero take a constant unit vector. The coordinates have degree \(s'(m-n)\). Multiply by a nonzero common section of \(H^{(N-1-s')(m-n)}\) and restore the twist. This gives a nonzero map \(H^p\to P_*\) with zero composite to the deformed \(Q_*\).

Its composite with the deformed \(j\) therefore lands in \(V'\). It cannot vanish. On the central fiber \(H^{-1}(R\Gamma(W(-p)))=0\) by (2), since the possible kernel is inside \(H^0(\mathcal O(-p)^k)=0\). It stays zero by upper semicontinuity for the perfect complex. Equivalently the space of sections of \(P_*(-p)\) killed by \(j\) remains zero. This proves (1).

[Check 114](receipts/114_kernel_line.json) enumerates the cohomological degrees, checks the twist arithmetic, and verifies the homogeneous minor construction on ten polynomial matrices. Deleting a syzygy entry or replacing the last row to give full generic rank destroys the kernel in the tests. The proof uses arbitrary sizes and arbitrary special choices of \(g,f\) of the stated ranks.
