# Lifting through a singular integral transform

This note gives an all-orders construction used in [the six-direction result](SIX.md). It works before taking any rank or dividing by a determinant. In particular it includes corners whose transform has rank zero. The output is a perfect complex on an ordinary varying abelian variety.

## The finite input

Use two Gaussian tori \(X,Y\) of complex dimension 16 with the standard product marking. Write \(p_i\) for the normalized holomorphic coframe and \(\xi,\eta\) for the two columns of **unrotated** antiholomorphic forms on \(X,Y\). Write \(\partial_i\) for the holomorphic derivatives dual to the corresponding \(p_i\). Products of forms are exterior products. Use a polystable hyperholomorphic bundle \(D\) on \(X\) with its fixed unitary connection. The application has projectively flat summands. Let \(K\) be a line on \(X\times Y\) with constant curvature, with real symmetric Hermitian matrix in the marking
\[
                   \mathcal M=\begin{pmatrix}R& d I\\d I&T\end{pmatrix},
                   \qquad d\ne0.
\]
All three blocks in this note are integral in the application. In the notation \(h_M=i p^t M\bar p\), use the same nonzero curvature constant \(\kappa\) throughout, so that the commutators of the Dolbeault operator with the holomorphic covariant derivatives on a line are the entries of \(\kappa M\bar p\).

On \(Y\) vary the scalar Dolbeault operator by \(\sum (a\eta)_i\partial_i^Y\) for a symmetric matrix \(a\) linear in formal parameters. This gives the graph with holomorphic generators \(p-a\eta\). Changing all parameter signs just changes the chart sign. Define
\[
 B=\frac{a^t T-T a}{d^2},\qquad
 b^t=a+RB,\qquad
 H_0=aR-Ra^t+RBR,\qquad
 \beta=\tfrac\kappa2\,\xi^t H_0\xi .                                    \tag{1}
\]
Here \(b\) is an auxiliary matrix, distinct from the arrows denoted by \(b\) in the stability test. Let \(z_i\) be the unrescaled commutators for \(D\), as a column \(z\). The **only input equation** is a square in ordinary Ext on \(X\),
\[
                 f^2=-\left[(b\xi)^t z+\tfrac1{2\kappa}z^t Bz+\beta\right].
                                                                            \tag{2}
\]
Take \(f\) of positive parameter order, allowing a substitution into the base parameters. With \(E\) the Hermitian slope matrix of a projectively flat summand, the expression in brackets there is represented by
\[
  \tfrac\kappa2\xi^t
   \big( a(E+R)-(E+R)a^t+(E+R)B(E+R)\big)\xi .                          \tag{3}
\]
This follows by inserting \(z=\kappa E\xi\). In particular there is no inverse of \(E+R\).

If (2) holds, the integral transform \(Rp_{Y*}(p_X^*D\otimes K)\) lifts formally over the substituted graph. With a compatible raising and lowering grading one can remove the substitution, changing the center from \(D\) to a filtered bundle with graded sum \(D\). The proof is explicit.

## Two commuting actions

Work locally in smooth frames flat for the holomorphic parts of both connections. These frames exist since the \((2,0)\) curvatures vanish, by the conjugate Dolbeault lemma. Changes of these frames have all holomorphic derivatives zero. Write the two Dolbeault operators as \(\bar\partial+A\) and \(\bar\partial+L\). Then \(z_i=-\partial_i^X A\), and
\[
       -\partial^X L=\kappa(R\xi+d\eta),\qquad
       -\partial^Y L=\kappa(d\xi+T\eta).
\]
These equations refer to each derivative of the connection one-form. In particular the holomorphic derivatives of \(L\) of order two vanish.

Use the constant product
\[
   u*v=\sum_{k\ge0}\frac{1}{k!(2\kappa)^k}
   B_{i_1j_1}\cdots B_{i_kj_k}
   (\partial^X_{i_1}\cdots\partial^X_{i_k}u)
   (\partial^X_{j_1}\cdots\partial^X_{j_k}v).                            \tag{4}
\]
Repeated indices are summed. This is a finite calculation on each parameter thickening. Associativity follows by distributing the derivatives in a triple product. Either order gives the exponential of the sum of the three commuting bidifferential operators on pairs \(12,13,23\), followed by ordinary multiplication. Forms use the usual graded signs. Frame transitions and their antiholomorphic derivatives have no positive-order corrections to their products. Thus holomorphic covariant derivatives on endomorphisms are the global meaning of the derivatives in (4).

On forms with values in \(p_X^*D\otimes K\), take
\[
 \begin{split}
 d_0 &=\bar\partial_X+\bar\partial_Y+
                 \sum_i(b\xi)_i\partial_i^X+\sum_i(a\eta)_i\partial_i^Y,\\
 \mathscr D s&=d_0 s+(A+x)*s+(-1)^{|s|}s*L .                          \tag{5}
 \end{split}
\]
The unknown \(x\) is an endomorphism one-form on \(X\) of positive parameter order. The ordinary inhomogeneous transformation laws for \(A,L\) cancel the frame derivatives of \(d_0\), by the preceding observation. Thus (5) glues. The operator \(d_0\) is a square-zero derivation. Left multiplication and the signed right multiplication anticommute in these degrees. Squaring gives the two curvatures acting on the left and right respectively,
\[
             d_0(A+x)+(A+x)*(A+x),\qquad d_0 L-L*L .
\]
For the right side the minus sign is important. Since \(L\) has only first derivatives, the coefficient matrix of the latter curvature, with factor \(\kappa/2\) removed, is
\[
 \begin{pmatrix}b&0\\0&a\end{pmatrix}^{\!t}\mathcal M
 -\mathcal M\begin{pmatrix}b&0\\0&a\end{pmatrix}
 -\mathcal M\begin{pmatrix} B&0\\0&0\end{pmatrix}\mathcal M
                         =\begin{pmatrix}H_0&0\\0&0\end{pmatrix}.
\]
This is (1), verified on the seven graph generators in [24](../receipts/24_six.json). Hence the right curvature is exactly \(\beta\), central for (4), and we can add it to the left curvature. The [polynomial control](../receipts/25_product.json) tests the two actions and the sign on an affine right connection with nonconstant left coefficients. It also detects replacing the exponential by its first-order truncation.

## Why there are no further equations in Ext

Use the two differentials on \(\operatorname{End}D\) in the [Wave 2 curvature proof](../../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md). Denote them by \(\delta\) for the Dolbeault differential and \(\delta'\) for the quaternionic partner. Locally \(\delta'=\sum_i q_i\partial_i^X\), with the rotated forms \(q\) on \(X\) an invertible constant change from \(\xi\). The kernel \(\mathcal B\) of \(\delta'\) contains the image \(\mathcal I\), and \(\mathcal B/\mathcal I\) with the ordinary product is the Ext algebra. The differential \(\delta\) induces zero there and \((\mathcal I,\delta)\) is acyclic. In detail the two Laplacians coincide, the harmonic spaces agree, and \(\delta^*\) anticommutes with \(\delta'\). Applying \(\delta^*\) times the Green operator to a closed element of \(\mathcal I\) supplies a primitive in \(\mathcal I\).

In these local frames \(\delta'A=0\) in the sense of the exterior derivative \(\sum q_i\partial_i^X\) on its entries, by hyperholomorphicity. Thus each \(\partial_i^X A\) is a global \(\delta'\)-closed endomorphism form. All derivatives of \(A\) of order at least two are globally \(\delta'\)-exact. Indeed for a global closed form \(v\), \(\partial_i^X v=\delta'(\iota_i v)\) with contraction in the \(q\)-frame. This applies starting at the first derivatives of \(A\). The first derivatives themselves need not be exact since \(A\) has an inhomogeneous frame law.

Take \(x\) in \(\mathcal B\). Every differentiated \(x\) in the positive-order part of the product is exact by the same formula. Expanding the total curvature thus gives an element of \(\mathcal B\) with image in \(\mathcal B/\mathcal I\) equal to
\[
                     [x]^2+\left[(b\xi)^t z+\tfrac1{2\kappa}z^tBz+\beta\right].
\]
In this expansion the undifferentiated connection terms on \(x\) combine with its ordinary derivative to give the global \(\delta x\). The ordinary curvature of \(A\) is zero. This accounts for every term, including the term linear in \(B\) with two first derivatives of \(A\).

Choose harmonic lifts of \(f\) for the initial \(x\). By (2) the curvature lies in \(\mathcal I\). Its lowest nonzero homogeneous coefficient is \(\delta\)-closed. Indeed the Bianchi identity for the left curvature is the derivation identity for \(d_0+[A+x,-]_*\), and the added constant scalar \(\beta\) is closed and central. The zeroth-order differential is \(\delta\). Subtract a primitive in \(\mathcal I\) at this order and repeat. This constructs (5) with \(\mathscr D^2=0\) to every order.

This argument uses a product on the auxiliary \(X\)-variables only. For a scalar function of \(Y\), (5) obeys the ordinary Leibniz rule for the varying Dolbeault operator of \(Y\). No deformation of the multiplication of functions on the target is used.

## The output is a compatible perfect complex

Here are details avoiding a cohomology concentration assumption on the transform. On an Artin parameter thickening use the bounded complex of sheaves on \(Y\) obtained by taking smooth forms over \(X\) times each open set of \(Y\), with differential (5). The functions killed by the deformed scalar Dolbeault operator form the structure sheaf of the marked graph. The complex is linear over this sheaf. Its terms are flat over the Artin parameter ring since as modules over that ring they are scalar extensions of the smooth sections. All reductions between thickenings therefore compute derived reductions. At the central point, ordinary Dolbeault resolution and acyclicity of fine sheaves on the inverse images of opens identify this complex with the analytic derived direct image. It is bounded coherent and perfect there.

To justify perfection on the thickenings, filter by powers of the parameter ideal. The graded complexes are finite sums of the central one, so all cohomology sheaves are coherent. Locally the derived restriction to the central fiber agrees with the derived reduction over the Artin base by flatness of the target family. In particular the further derived fiber at any closed point is bounded. A bounded coherent complex over a Noetherian local ring with bounded derived residue fiber is perfect. One can see this with a bounded-above finite free resolution, cancelling unit entries until all differentials are zero modulo the maximal ideal. The remaining free modules are read off on the residue fiber. This is also a local assertion on a neighborhood, by taking a finite truncation and using openness of freeness of its last syzygy. Thus the output is perfect on every thickening.

For the passage to algebraic classes in the application, the target graph lies in the polarized family. Pass to a smooth level cover near the chosen point and use the algebraic abelian scheme there. GAGA on each projective Artin fiber identifies the bounded coherent derived categories, by coherent GAGA, Ext comparison and induction on truncations. Perfectness and restriction are preserved, using local finite free resolutions or faithful flatness of analytification. The compatible objects give formal points of the stack of universally gluable relatively perfect complexes when the central object has zero negative self-Ext. By [Lieblich, Theorem 4.2.1](https://arxiv.org/pdf/math/0502198#page=25) this stack for a flat proper family of finite presentation is algebraic and locally of finite presentation. In our case the family is smooth projective. The negative Ext condition is checked in [the application](SIX.md).

Lift the formal points compatibly to a smooth atlas through a point of the central fiber, by formal smoothness. In local analytic coordinates on the base, if these points cover its formal graph, analytic Artin approximation gives a holomorphic section of the atlas locally over the prescribed graph. More explicitly, restrict to a finite-type chart of the atlas around the point and solve its local analytic equations for a section with the base parameters fixed as independent variables. The formal section supplies the formal solution. Approximation through the constant term suffices, by the convergent power series theorem in [Rond's account of Artin approximation](https://arxiv.org/abs/1506.04717). Alternatively dominance follows immediately by pulling back a putative nonzero equation of the image. The marked character is locally constant under pullback of the universal perfect family. This follows from its class in topological \(K\)-theory and local topological triviality of the abelian scheme. On a level cover fixing the requisite invariant class, an analytic open locus with that algebraic class suffices for the entire connected slice. One may use the countable family of proper relative Hilbert schemes for the positive and negative parts of rational cycles, as in the [metric argument](../../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md). On a connected component equality to the fixed class propagates by local constancy. A countable union of proper closed images cannot contain an analytic open set. This passage uses one formal family, even at the points where the integral transform has cohomology in several degrees.
