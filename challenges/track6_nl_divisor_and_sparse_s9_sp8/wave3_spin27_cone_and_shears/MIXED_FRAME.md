# One determinant with arbitrary signed column twists

Use the jet and surface neighborhood \(Z_n\subset Y\) of [the one-pole argument](ONE_POLE.md). Let \(G\) be a rank \(r\) bundle on this neighborhood with trivial determinant. Suppose its half trace of the Atiyah square with ambient forms on \(Z_{n-1}\) is the restriction of \(z\in H^2(Y,\Omega^2)\). For **any integers** \(t_i\), set
\[
              A=\bigoplus_{i=1}^r L^{-t_i},\qquad m=\sum_i t_i .
\]
Suppose
\[
       1\le m,\qquad n\ge3m+4
\]
and there is a map \(P:A|_{Z_n}\to G\) with determinant nonzero on the central neighborhood, possibly zero on the whole reduced surface. The one-equation test then holds for
\[
                       z-\tfrac12\sum t_i^2\,c_1(L)^2.                 \tag{1}
\]
Thus the cost in pole degree is the **signed sum** \(m\), even if individual twists have arbitrarily large absolute value. The polar-square coefficient need not stay bounded in [the period return](SUPPORTED_PERIODS.md).

Here is the calculation, including the change of source frame. Write \(g_{ij},h_{ij}\) for the transitions of \(G,A\) and \(P_i\) for the matrices, so \(g_{ij}P_j=P_i h_{ij}\). Put \(U(a,b)=\operatorname{tr}(a^{-1}da\wedge db\,b^{-1})\) and \(V(a)=\operatorname{tr}((a^{-1}da)^3)/3\). For invertible matrices let
\[
              W_{ij}=U(g_{ij},P_j)-U(P_i,h_{ij}).
\]
Then
\[
 \begin{split}
   (\delta W)_{ijk}&=U(g_{ij},g_{jk})-U(h_{ij},h_{jk}),\\
        dW_{ij}&=V(g_{ij})-V(h_{ij})+V(P_j)-V(P_i).
 \end{split}                                                          \tag{2}
\]
Indeed the first two target terms in the Cech boundary give \(U(g_{ij},g_{jk})-U(g_{ij},g_{jk}P_k)\) by (1) of [the frame calculation](FRAME_POLE.md). Substitute \(P_jh_{jk}\) and combine with \(U(g_{ij},P_j)-U(P_j,h_{jk})\) to get the remaining term \(-U(g_{ij}P_j,h_{jk})\). Replace \(g_{ij}P_j\) by \(P_i h_{ij}\) to finish. Exterior differentiation gives the second identity since \(V(g_{ij}P_j)=V(P_i h_{ij})\).

Thus \((W+V(P))/2\) has total derivative the difference of the two cocycles for \(G,A\). Their projected difference is (1). In particular the source line transitions do contribute unless the corresponding expression vanishes.

As in [the single frame proof](FRAME_POLE.md), each term of \(W\) has at most a simple pole in the determinant and \(V(P)\) at most a double pole. The same rank-one adjugate calculation proves the latter divisibility with a nontrivial source. Using the line \(\det G\otimes\det A^{-1}=L^m\) to clear these powers, (2) consists of polynomial identities in one free matrix and its differential with invertible changes of frames on the **two** sides. They therefore hold before specializing to the nilpotents of the neighborhood. The determinant extends uniquely by the ideal calculation since \(n>m\), and is nonzero centrally on \(Y\). This gives the primitive in the pole complex needed for [the one-equation argument](ONE_POLE.md). A potentially very large twist of a column enters the equality (1), and has no role in its order requirement.

[Check 295](receipts/295_mixed_frame.json) evaluates both transition identities on matrices of exterior forms with a changing source, and tests a signed total against unsigned and single-column bounds.
