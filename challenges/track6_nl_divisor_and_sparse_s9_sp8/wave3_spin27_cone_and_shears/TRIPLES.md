# Primitive triples at trace equality

At the nonzero equality ray of [the trace proof](TRACE_BOUND.md), put \(r=\operatorname{rk}D\), \(a>0\) for the coefficient of \(Z\). Use the parameters \(h,k\) given by
\[
     \operatorname{ch}_4(D)=\frac{a^2}{r}h\,\frac{Z^2}{2},\qquad
     \operatorname{ch}_6(D)=\frac{a^3}{r^2}k\,\frac{Z^3}{6}.
\]
These components are multiples of the given powers by [the invariant calculation](RELATIONS.md). The powers are nonzero, also seen below. In the earlier normalization \(\rho=11h/12\). We have
\[
                   \boxed{\quad h\ge4/7,\qquad k\ge5h^2/14.\quad}       \tag{1}
\]
Thus \(\rho\ge11/21\) for **arbitrary** stable vertices or irreducible square-zero systems. This strengthens the \(11/27\) bound in [the two-plane proof](FOURTH.md) and recovers its better real symmetric bound without the slope assumption.

In particular the rank must be at least **four**. Indeed at ranks two and three \(c_4=0\), so the fourth character is \(c_2^2/12\) and \(h=r/6\), below \(4/7\). A line of zero first class has zero second character. The proof does not use the fixed full character in the fourfold problem.

## Getting a primitive subspace in degree three

By [the Wave 2 stability argument](../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md) the square-zero hypotheses give a stable hyperholomorphic bundle of the same character. Work in its ordinary Ext algebra, using \(p,q,z,\sigma_m,\nu_m,\natural\) from [the trace proof](TRACE_BOUND.md). The obstructions \(o_{g_j}\) all vanish there by trace equality applied to the single stable bundle. Also \(o_I=0\). For every degree-one class \(u\), the trace identity consequently gives
\[
                   N_A\sigma_m(u)=0,\qquad A=I,g_0,\ldots,g_6 .
                                                                         \tag{2}
\]
This is true for arbitrary \(u\), including ones outside the translation and scalar subspace.

Give even indices of \(p,q\) color weight \(+1\), odd indices weight \(-1\). This is a weight convention on the exterior coordinate algebra. No group action on the bundle or its Ext algebra is assumed. We need the following consequence of (2):
\[
             \sigma_m(u)\text{ has only color weights }1,-1
                           \qquad(0\le m\le3).                        \tag{3}
\]
Indeed it has bidegree \((m,m+1)\). With doubled coordinates for the \(D_5\) root system, the first weight is the difference of the two degrees, here \(-1\). The joint kernel of the eight lowerings on an irreducible representation lies entirely at the minimum first coordinate. To see this, if the kernel at some coordinate is nonempty it is preserved by the degree-zero Lie algebra. Choose a lowest vector for that Levi action there. It is killed by all negative root operators for the compatible order, hence is the lowest vector of the full irreducible representation. The minimum first coordinate is minus the largest coordinate of the dominant weight. This follows as well from the signed permutation Weyl group. The only dominant weights with largest doubled coordinate 1 are the two half-spin weights \((1,1,1,1,\pm1)\).

For completeness let \(C_d\) be the weight multiplicity table for \(\Lambda^d\) of the two copies of the half-spin representation on \(P\oplus Q\), keeping the extra color weight. By [the identification in the relation proof](RELATIONS.md) one may use the sixteen sign vectors of product one once per color. For \(\delta=(8,6,4,2,0)\), take the alternating sum of \(C_d(\lambda+\delta-w\delta,c)\) over even sign changes and permutations \(w\) with the permutation sign, by [the Weyl character formula](https://math.mit.edu/~etingof/lnlg.pdf#page=112). For \(d=1,3,5,7\) the nonzero half-spin multiplicities have last sign \(+,-,+,-\), respectively, and occur once at each of the two colors \(c=1,-1\). This proves (3). Counting a torus weight alone would give the wrong answer. For instance the unwanted color 3 occurs with multiplicity 230 at the specified half-spin weight in exterior degree five before subtraction.

Consider any product of three letters, each a scalar \(q_i\) with \(i\) even or a translation \(z_j\) with \(j\) odd. We claim that the harmonic class is primitive for every diagonal metric giving equal lengths to the two entries of each quaternionic pair. The associated symplectic form \(F'\) has color weight zero. Write \(m\) for the number of translations in the triple and \(w\) for the triple. In \(\operatorname{tr}(wu)\) the selected \(p\)-part of \(\sigma_m(u)\) has weight \(-m\). To pair to the top with the \(3-m\) scalar letters and a power of \(F'\), the remaining \(q\)-part would need weight \(-(3-m)\). This would give weight \(-3\) in (3), impossible. Hence
\[
                             \nu_2(wu)=0
\]
for every \(u\) of degree one. The form on the left uses the chosen metric. The degree-two trace pairing against degree one here is in total exterior degree four.

This proves primitivity. In detail, on harmonic representatives contraction by the metric symplectic bivector preserves harmonicity by [the Laplacian calculation](TRACE_BOUND.md). Pairing the contraction of a three-form with \(u\) in degree one is precisely the preceding top pairing, by exterior adjunction. The degree-one pairing is nondegenerate. The same facts hold for all the indicated metrics. Hyperholomorphicity of the connection is unchanged, and its parallel endomorphisms stay scalar. On primitive degree three the form
\[
                        -\nu_3(w w^\natural)
\]
is nonnegative. In a unitary paired frame this follows by expanding the top trace and using the primitive relation, giving the squared norm of the harmonic representative. Explicitly, the pairing of two degree-three monomials against the fifth divided power of \(F'\) is the six-index Pfaffian of their symplectic pairings. After conjugation on the second triple the terms pairing the two triples across give minus the Hermitian determinant. Every other term includes a contraction within each triple and hence vanishes on primitives. Coefficient indices contract by the Hilbert-Schmidt trace. This explains the sign.

## Two exact matrices

Use inverse metric weights one on the first three pairs and \(s>0\) on the other five. Take \(s\) to zero after computing the pairing. It has a finite limit given by taking just the exterior coefficient on \(q_0,\ldots,q_5\) after trace. We do not take a limit of the harmonic representatives. Use the following four triples or sums, with products in the order shown:
\[
\begin{split}
 X={}&q_0q_2q_4,\\
 Y={}&(z_1z_3-z_5z_7+z_9z_{11}+z_{13}z_{15})q_4\\
     &+(-z_1z_5-z_3z_7-z_9z_{13}+z_{11}z_{15})q_2\\
     &+(-z_1z_7+z_3z_5+z_9z_{15}+z_{11}z_{13})q_0,\\
 U={}&z_1q_0q_2-z_5q_2q_4-z_7q_0q_4,\\
 V={}&-3z_1z_5z_7+z_1z_9z_{11}+z_1z_{13}z_{15}
             -z_5z_9z_{15}-z_5z_{11}z_{13}-z_7z_9z_{13}+z_7z_{11}z_{15}.
\end{split}
\]
The limiting matrices of the nonnegative form for \((X,Y)\) and \((U,V)\) are
\[
         \begin{pmatrix}r&48a\\48a&4032h a^2/r\end{pmatrix},
         \qquad
         \begin{pmatrix}
               30a&600h a^2/r\\
               600h a^2/r&33600k a^3/r^2
         \end{pmatrix}.
\]
Their determinants give (1).

Here is the full coefficient rule for these small tests. In \(pp\bar p\bar p\) notation the negative coefficient matrix of \(Z\) is
\[
           T=2\left(I+\sum_j\Lambda^2g_j\right)+4ff^t ,
\]
where \(f\) is the vector of upper triangular entries of \(\epsilon\). Thus the normalized two-translation trace into \(q\)-pairs is \(T\Lambda^2\epsilon\). The four-translation and six-translation traces for the divided powers are its exterior divided square and cube using both sets of indices. For instance fix the first translation, choose its partner, choose two output indices, and multiply the remaining divided power with the signs for those two shuffles. The signs in \(\sigma_{2l}\) give \((-1)^l\), exactly the signs already included in these powers. Conjugating a letter \(q_i\) or \(z_i\) changes the index to its partner with sign \((-1)^i\). For \(z_i\) this follows by writing the normalized curvature in hyperholomorphic coefficient axes, as in [the plane calculation](PLANE_ENERGY.md).

[Check 175](receipts/175_triples.json) uses these rules directly and supplies the full metric polynomials by adding the 56 coordinate triple contributions. It tests the color multiplicities, a reversed coefficient, an omitted conjugation sign and a value below the fourth-character bound.
