# Six lines with two kinds of torsion labels

On \(E_i^4\) there is an irreducible uncurved system of rank **six**, one line at each of
\[
                  2k(-I,\ Z,\ -Z,\ X,\ -X,\ I)
\]
in Poincare coordinates for any positive integer \(k\). Here \(X,Z\) are the two real symmetric traceless Pauli matrices. The arrows occur in both directions between the two end vertices and the four middle vertices, with no other edges. Products returning to their source vanish separately. Products between other endpoints are nonzero on individual paths and cancel. The changes of direction in these cancellations include 45 degrees, with just one copy at each vertex.

This graph is the small fan \(K_{2,4}\). The idea of testing a fan came from the commuting matrix problem in [Chernyak, Sinitsyn and Sun](https://arxiv.org/abs/1911.12219). The torsion labels, identifications with Ext and tests below are independent calculations. In particular an ordinary matrix identity at the origin of a torus would be insufficient.

## Lines and labels

Let \(x,y\) be the two coordinates of a point of \(E_i^2\) in the source of a graph. For each displayed symmetric matrix \(S\) use the graph of \(S\) in \(E_i^2\times E_i^2\). The Poincare transform on the second factor gives a line with Hermitian matrix \(X\otimes S\), up to common sign, as in [the four-line construction](../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md). Equivalently pull the lines back by the Gaussian matrix with block rows \((I,I),(I,-I)\) to obtain \(2H\otimes S\) with \(H=\operatorname{diag}(1,-1)\). The pullback on Ext is injective by trace. The lines have degree zero and are hyperholomorphic. They sum to first character zero.

Use indices \(0,1,2,3,4,5\) in the order above. The four middle rows \(u_j\) are
\[
                 (1,0),\ (0,1),\ (1,1),\ (-1,1)
\]
and \(v_j=(-u_{j,2},u_{j,1})\). The two forward changes through \(j\) are \(d_j u_j u_j^t,d_j v_j v_j^t\) with \(d_j=4k/|u_j|^2\). For either oriented edge with row \(u\) we specify a function on \(E_i[d_j]\) supported on the two-torsion. Its value \(w\) at \(\xi\) means the arrow on the connected component \(u^t(x,y)=\xi\), with normal \(wu\) in the quotient by the tangent of the source graph. Use the same row in both orientations. Such a class is restriction to the component followed by the boundary of its divisor sequence in the target graph, with normal lift mapping to \(wu\). The derivative of the graph difference has exactly the required image.

Write \(A=1/2,\ B=i/2,\ K=\{0,B\}\) in \(E_i\). In the table a set denotes its indicator with the indicated sign.

| \(j\) | \(0\to j\) | \(j\to0\) | \(j\to5\) | \(5\to j\) |
|---|---|---|---|---|
| 1 | \(A+K\) | \(K\) | \(K\) | \(-(A+K)\) |
| 2 | \(K\) | \(-(A+K)\) | \(-(A+K)\) | \(-K\) |
| 3 | \(\{0\}\) | \(\{B\}\) | \(\{B\}\) | \(-\{0\}\) |
| 4 | \(\{B\}\) | \(-\{0\}\) | \(-\{0\}\) | \(-\{B\}\) |

The first two arrows in a row use \(u_j\), the last two \(v_j\).

## Products on the entire torus

Opposite arrows have disjoint support. Each return vanishes since it factors through Ext between disjoint components. For other length-two paths the endpoint difference is nonsingular. Thus the graphs intersect in isolated transverse points, and the global product is detected by the local values. At each point the product is the ordered determinant of the two normal vectors, with a common convention on sign. Indeed the local graph equations provide a Koszul resolution. Contraction by the first normal is a degree-one chain map since the two graph equations differ by a multiple of that vector and its contraction squares to zero. Composition gives the determinant. This is also the local calculation of the four-line construction.

A nonzero path value forces two independent linear combinations of \(x,y\) with determinant of magnitude one or two to be two-torsion. Hence \(x,y\in E_i[4]\), **for every \(k\)**. On each of these 256 pairs form the two matrices \(J_1,J_2\) with entries the two normal coordinates. The local sums between distinct endpoints are the entries of their commutator. [Verifier 84](verify_84_fan.py) checks all components. There are 96 nonzero local products on 48 pairs of an ordered endpoint and a point. Each time precisely two products cancel. Eight of these tests require at least one coordinate of exact order four. Changing both signs between 0 and 1 keeps all returns zero but breaks the commutator. Changing a coset can destroy disjointness. See [the receipt](receipts/84_fan.json).

Every arrow in the table is nonzero and the directed graph is strongly connected. Since the six lines are distinct and each has multiplicity one, this proves irreducibility.

A useful additional feature concerns the coefficients aggregated over equal line ratios. For the change \(d_j u_j u_j^t\) the only two contributing arrows are \(0\to j\) and \(j'\to5\), with \(j'\) the paired index under \((12)(34)\). The two labels agree up to a nonzero scalar, since \(v_{j'}=\pm u_j\), and changing sign on a two-torsion point fixes it. The table includes the compensating signs. In the graph coordinates one identifies these classes by a common shear of the target coordinate by the source graph. This shear is the common line twist after the relative transform. Under the rigidified Poincare addition formula it carries the label to the same component and normal. Thus the two coefficients aggregate to \(R_j=e_{j0}+e_{5j'}\) and the opposite coefficients to \(R_j^t\), up to scalars. Alternatively independence of two labels on one orientation would allow their sum to be taken in the coefficient span. The four commutators \([R_j,R_j^t]\) are diagonal and distinguish all six labels. Their joint projections and the step matrices generate the full matrix algebra **without requiring separate slope projectors**.

## Character

For \(k=1\) the normalized second character before the optional pullback has exterior matrix
\[
 \frac43\begin{pmatrix}
 0&0&0&0&0&1\\
 0&2&0&0&1&0\\
 0&0&1&0&0&0\\
 0&0&0&1&0&0\\
 0&1&0&0&2&0\\
 1&0&0&0&0&0
 \end{pmatrix}.
\]
The negative principal minor rules out a positive sum of surface projectors. On the two traceless axes \(X,Z\) the twice-contracted trace vanishes. The identity axis has nonzero trace in this test. This is a local fourfold system. Its use on the sixteenfold is in [the coupled grid](GRID.md).
