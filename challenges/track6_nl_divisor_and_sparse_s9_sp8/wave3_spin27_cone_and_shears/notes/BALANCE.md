# A six-dimensional family with the whole exponential character

There is a perfect complex of positive rank with a simultaneous unramified lift on the [six-dimensional slice](SIX.md) and
\[
               \boxed{\quad \operatorname{ch}/\operatorname{rk}
                       =\exp(\lambda Z),\qquad \lambda>0. \quad}       \tag{1}
\]
It uses only positive direct sums, products, isogenies, translations and twists of the critical transform. The full character is horizontal on **all seven directions**. The lift constructed here is still on six. Equality of the characters does not construct the seventh extension.

The proof has two parts. A rotation between copies removes one extra invariant in the middle degree. Its sign and the sign on the fourth character matter. A finite change in the tensor counts then matches all the powers of the invariant at once.

## Invariants of the six directions

Use \(P=C_4,\ Q=C_5,\ h=h_Q\) in the symmetric chart. Start with the complex \(\mathcal P\) of [the six-plane proof](SIX.md), before the addition of the 28 lines. Put
\[
 \chi=\operatorname{ch}(\mathcal P)/\operatorname{rk}\mathcal P,\qquad
 \chi_1=0,\qquad \chi_2=wZ-dh^2/2,\qquad
 w=11/116,\quad d=28/116 .
\]
Every component is killed by the six lowerings, by the lift. It is also killed by \(N_I\), since this holds for each exponential of a real symmetric slope and passes to singular corners by the polynomial calculation in that proof. Reality supplies the upperings. These seven pairs generate type \(B_4\). In the \(8+29+8\) grading of [the spin calculation](RELATIONS.md) keep one fewer Clifford direction. This gives the \(7+22+7\) grading and the spin representation of dimension 16 on each of two copies. Equivalently the doubled weights restrict from five sign entries with fixed parity to all signs on four entries.

The last multiplicity space carries the color group of unit quaternions
\[
       t_0 I+t_1 IIJ+t_2 IJX+t_3 IJZ,\qquad \sum t_i^2=1 .
\]
These matrices commute with the five \(C_j\). They act on both elliptic blocks. The two-dimensional multiplicity representation is standard, since the three units act by the quaternion relations. Both \(Z\) and \(h\) are invariant under the retained group. For \(h\) this follows also from its commuting slope equations.

Here is the count in character degrees \(j=0,\ldots,16\), meaning exterior degrees \(2j\).
\[
\begin{array}{c|rrrrrrrrrrrrrrrrr}
 &0&1&2&3&4&5&6&7&8&9&10&11&12&13&14&15&16\\
 B_4\text{ and color}&1&1&2&2&3&3&4&4&6&4&4&3&3&2&2&1&1\\
 \mathbb Q[Z,h]&1&1&2&2&3&3&4&4&5&4&4&3&3&2&2&1&1
\end{array}
\]
[Verifier 27](../verify_27_singlets.py) decomposes the exterior powers of one spin copy using the Weyl denominator. For two copies it pairs dual summands in powers \(j,j\) and subtracts the pairings in powers \(j+1,j-1\). This removes color weight two from weight zero. Without color averaging, in degrees one, two and three the invariant counts are already \(1,2,2\). Adding the last direction gives \(D_5\). With color the only invariants then are the powers of \(Z\). The [receipt](../receipts/27_singlets.json) includes the three counts separately.

To verify the second row, write \(Z\) as the sum of the squares of the seven \(N_g E\), the form \(L\), and \(i(E+F),E-F\), as in [the symmetric marking](../../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md). One of these ten forms is \(-h\). Multiplying each of the other nine alternating matrices by the inverse matrix of \(h\) gives nine anticommuting matrices with square \(-1\). Thus the top exterior power of the linear combination with coefficients \(x\) is \((\sum x_i^2)^8 h^{16}\). For example, square the Pfaffian ratio and use the opposite eigenvalues of the traceless Clifford combination, then fix the sign on the \(h\) axis. Applying the Laplacian gives
\[
   \frac{Z^k h^{16-2k}}{h^{16}}=\prod_{i=0}^{k-1}\frac{2(12-i)}{15-2i}.
\]
The leading Hankel pivots through order five are \(1,48/325,128/845,1024/735,180224/245\). Pair complementary degrees to obtain the indicated dimensions, using the invariant upper bound above the middle degree.

## The extra coefficient

For a real spatial four-space \(U\), evaluate the restriction to both elliptic copies of \(U\) in orthonormal frames. Denote its top coefficient by brackets with subscript \(U\). This is a multilinear test, well defined also on real frames. Normalize it so that \([\exp(h_S)]_U=\det(S|_U)^2\) for a compressed symmetric matrix. Let \(A\) be the positive eigenspace of \(C_2\). Take \(B(t)\) to be the positive eigenspace of
\[
                     t_1 IIZ+t_2 IIX+t_3 IJJ,\qquad |t|=1 .
\]
Color fixes \(A\) and acts on the \(B(t)\) by all rotations. Indeed the commutators with the three quaternion units give the three coordinate rotations. The class \(h\) restricts to zero on each of these spaces by anticommutation. For \(Z^4/24\) the values are \(92160\) and \(215040\). One can compute both by taking the Gaussian expectation of the squared determinant with independent word coefficients of variance 3 on \(I,C_1,\ldots,C_5\), and 1 on the other symmetric words. The covariance identity in the symmetric marking gives the exponential of \(Z\). Thus
\[
           \ell(V)=[V]_A-\tfrac37\mathbb E_{t\in S^2}[V]_{B(t)}
\]
kills the polynomial part in degree eight. It commutes with color averaging. Its nonzero value below makes its kernel on the six-dimensional invariant space exactly the polynomial part.

Use \(g=(I+IIJ+IJX+IJZ)/2\), with \(g^3=-I\) acting trivially on the character. The exact results of [verifier 28](../verify_28_balance.py) are
\[
\begin{array}{c|ccc}
 &\chi_8&\chi_4^2&\chi_4(g\chi_4)\\
 A&64/29&25152/841&23424/841\\
 \text{average on }B&192/29&62016/841&52992/841\\
 \ell&-128/203&-9984/5887&4992/5887
\end{array}
\]
Here and below the product of characters means the total product in cohomology.

For reproducibility, set \(X=12(S+P),\ Y=PX-24I\) on each of the 2,304 paired corners. On the open set of invertible \(X\) the slope is \(YX^{-1}\) with mass proportional to \(\det(X)^2\). For an orthonormal four-frame of rows \(U\), take every minor of \(UYX^{-1}U^t\) multiplied by \(\det X\). These are polynomial. In the determinant of the rows \(UX,U^\perp X\) replace the appropriate rows of \(UX\) by rows of \(UY\) and account for their order. This is the same minor up to a common orientation sign. It continues through singular inputs. The square of the order-four entry gives the top integral. Products of complementary orders \(k,4-k\) give the fourth character on the two elliptic blocks. To pair two such characters, complement their row and column sets in each block, with their exterior signs. The common sign from the negative elliptic block cancels for the paired terms. For the rotated factor use the same frame multiplied by \(g\). The [receipt](../receipts/28_balance.json) gives the normalized values and quadrature.

For clarity about that quadrature, each top integrand is polynomial of degree at most eight in \(t\). For any fixed matrix \(V\) the compressed determinant is the degree-four coefficient in \(\det(1+s\Pi V)\) for the projector \(\Pi\) onto \(B(t)\), affine in \(t\). Use two determinants and polarize in the matrices. This argument passes to singular inputs by polynomial continuation. The quaternion units permute the weighted input list and commute with \(P\). They flip pairs of signs in \(t\), and \(g\) normalizes them. The common action of \(C_1P\) flips all three signs. It fixes the character by the retained spin brackets and commutes with \(g\). Thus only even powers occur. The 15 evaluations integrate all even monomials through degree eight. The signed weights at this step only evaluate an integral. The geometric color average below has strictly positive weights.

Let \(\Phi\) be the color average of the mixture
\[
                 \frac{10\,\chi^3+107\,\chi(g\chi)(g^2\chi)}{117},
\]
also averaged with the exchange of the two elliptic blocks. That exchange reverses the slopes, so only even character degrees remain. It normalizes the six-dimensional graph. The two values of \(\ell\) in degree eight before mixing are
\[
             -41088/5887,\qquad 3840/5887 .
\]
Indeed each value is three times the first column plus three times the corresponding product column. Any term involving only one factor of degree at least four and at least one positive lower degree reduces after averaging to a polynomial, since degrees below four are already color invariant. Thus \(10\) and \(107\) cancel the only extra invariant. We have proved \(\Phi\in\mathbb Q[Z,h^2]\).

The coefficient on \(Z^2\) in the averaged \(\chi_4\) is \(145w^2/363\). To read it, integrate on \(A\) against the fourth divided power of the product polarization. This test is color invariant and annihilates every term with \(h\). For \(\chi_4\) it gives \(600/29\), and for \(Z^2/2\) it gives \(2880\). Both are computed by complementary principal minors. In particular
\[
  \log\Phi=WZ-Dh^2/2+bZ^2+\text{other terms},\qquad
   W=33/116,\quad D=21/29,\quad b=-73/26912 .
\]
Here \(b=3w^2(145/363-1/2)\). The other terms have character degree at least four and contain \(h^2\) if of degree four.

## Finite positive correction

First realize the color average by a finite sum. It suffices to integrate polynomials in the unit quaternion through degree 16. Indeed these are matrix coefficients on exterior powers of degrees at most 16. The higher powers are dual to lower powers and the group acts orthogonally with determinant one. [Verifier 29](../verify_29_cubature.py) uses the signed permutations of 15 integer vectors divided by their integer lengths. It solves for 15 positive rational orbit masses by matching the even monomials of degree 16 and checks the lower degrees. Its [receipt](../receipts/29_cubature.json) specifies all 2,584 points by orbits. For a common multiplier \(M=25740\), products of any point with \(1,g,g^2\) become integral after multiplication by \(M\). Use these isogenies and, from now on, write \(Z'=M^4Z,\ h'=M^2 h\). All triple ranks agree, so clearing the positive rational masses gives an object of positive rank with normalized character \(\Phi(Z',h')\).

Here is a finite prescription for the remaining multiplicities. Lift \(\Phi\) to the free polynomial algebra in \(Z',h'\) truncated in weighted degree 16, with weights 2 and 1. In each even degree \(j\) one can take just the powers \((Z')^i(h')^{j-2i}\) with \(0\le i\le\min(j,16-j)/2\), by the pairing computation. Determine their coefficients by that same nonsingular pairing. In this free algebra put \(T=\log\Phi\), of weight at least two. Solve for \(Z'\) as a polynomial in \(T,h'\) by increasing weight. This works because the linear coefficient of \(Z'\) is \(W\ne0\). Set
\[
                 F(T,h')=WZ'(T,h')-T .
\]
In ordinary total degree the first terms of \(F\) are \(Dh'^2/2-bT^2/W^2\). All remaining monomials have total degree at least three, since \(h'\) appears evenly. The negative sign of \(b\) supplies a positive variance.

Take \(x=2/11,\ y=3/5\), and let \(L_0\) be the sum of the absolute coefficients of total degree at least three in \(F(U/x,V/y)\). Choose any positive integer \(N\) divisible by 55 and at least \(10^{40}(1+L_0)\). Set \(m=N^2\). Use a grid of tensor counts and line twists
\[
              n=m+Nx i,\qquad k=Ny j,\qquad
              -5\le i\le5,\quad -8\le j\le8
\]
with integer \(i,j\). Thus \(n>0\) and \(k\) is integral. Choose a law for the grid by requiring, through \(2p+q\le16\), that the moments of \(i^p j^q\) be \(p!q!\) times the coefficient of \(U^p V^q\) in
\[
                        \exp\!\left(m F(U/(Nx),V/(Ny))\right).          \tag{2}
\]
Fill the unused moments in \(0\le p\le10,\ 0\le q\le16\) with those of independent centered Gaussians of variances \(73/36,175/87\). These are exactly the variances from the quadratic terms of (2). Apply the resulting linear functional to the products of the cardinal interpolation polynomials of the two grids. This gives rational weights and matches all assigned moments by interpolation.

The weights are strictly positive. For the Gaussian alone the minimum product weight exceeds \(10^{-11}\), as checked in [29](../receipts/29_cubature.json). In the coefficient sum norm the higher part of the exponent of (2) is at most \(10^{-40}\). The quadratic part has norm less than three. The resulting change in the exponential has norm at most \(54\cdot10^{-40}\) by the exponential series. Multiply by \(8!16!\) and the two maximum coefficient sums of the cardinal polynomials. The same verifier checks that the resulting bound is less than half the minimum weight. This is a convenient large finite choice of \(N\). There is no optimization of rank here.

Substitute \(U=NxT,\ V=Nyh'\). By (2), in the truncated algebra,
\[
       \mathbb E[\Phi^n e^{kh'}]
          = e^{mT}\exp(m F(T,h'))=\exp(mW Z').
\]
Use tensor powers, integral twists, and direct sums with multiplicities proportional to probability divided by the rank of that power. Clear denominators. This proves (1) with \(\lambda=mWM^4\). All the choices are finite. The verification uses bounds uniform in the higher coefficients and does not enumerate the resulting summands.

## Lifting the products

Color maps commute with the graph. The elliptic exchange acts on the coordinate parameters by signs, so pull back its family over the corresponding base change. The line of class \(h\) lifts there by its commuting equation. Products, translations and the indicated sums thus give the simultaneous formal lift. For translations one chooses any compatible sections through the required central points, using smoothness of the abelian scheme.

We give the negative Ext check for passage to [an algebraic family](TRANSFORM.md). A transformed corner with spatial corank \(a\) is filtered, allowing finite splittings, by bundles on translates of a subtorus of codimension \(2a\), pushed forward and shifted by \([-a]\). Indeed on a splitting isogeny separate the kernel and its complement by rational congruence. In the source the twisted bundle splits into lines. The nondegenerate part has index \(8-a\). A flat line on the kernel has Fourier transform a point shifted by \([-2a]\), by [Mukai's inversion and translation formulas](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/BDBEBAC584BE15236C2D62C383A34245/S002776300001922Xa.pdf/duality-between-dx-and-with-its-application-to-picard-sheaves.pdf). The shift by eight gives the asserted shift. One can compute after pullback on the source since the pushforward back contains the original object as a direct summand by trace. Under Fourier transform the resulting change on the target is finite etale pushforward, by flat base change for the Poincare kernel. Such a pushforward preserves this description, including direct summands. The common target twists and isogenies preserve it as well.

Translate the individual factors of each tensor product independently and generally. Every choice of supports then meets transversely or has empty intersection. In fact, if their normal quotients together are not surjectively covered by the torus, the list of translates with nonempty intersection is contained in a proper closed subset. There are only finitely many choices. The derived products of the graded pieces are consequently either zero or still of the displayed form, with coranks added.

Between two such pieces of codimensions \(2a,2c\) the unshifted Ext of the underlying sheaves vanishes below \(\max(0,2a-2c)\). The Koszul resolution of the first subtorus restricts to a sequence on the second with at least that many independent local equations at a common point, by the tangent dimensions. Use the dual Koszul complex and then the local to global Ext sequence. The shift changes the Ext index from \(k\) to \(k+a-c\). Thus the shifted Ext vanishes for \(k<|a-c|\), in particular for negative \(k\). The same negative vanishing passes through the finite filtrations by exact triangles. This supplies exactly the Ext hypothesis used for the six-dimensional algebraization.

The result removes a character mismatch in higher degrees. It still uses a direct sum of products whose separate characters need not be horizontal on the seventh direction. The remaining problem is to solve the extension equations coupling these pieces, or give a different irreducible presentation.
