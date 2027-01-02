# A uniform error for section counts on a surface

Use the marked fourfold, principal units \(\theta\), \(H=e\theta\) very ample and \(S\subset Y\subset X\) a sufficiently general flag of two cuts by \(H\). Put \(K_S\equiv k_S\theta\), \(v_S=\theta^2|_S\) integrated, and write \(E(t)\) for a twist by a line of class \(t\theta\), allowing a flat factor. We use flat factors coming from \(X\). Let \(\lambda_i\) be the slopes of a bundle \(E\) of fixed rank on \(X\). With the defect \(D=D(E)\) in principal units one has
\[
 \begin{split}
 h^0(S,E(t))&=\frac{v_S}2\sum_i
                (\lambda_i+t-k_S/2)_+^2+O(1+D),\\
 h^1(S,E(t))&=O(1+D),\\
 h^1(Y,E(t))&=O((1+D)^2)\quad\text{if }t\le-\lambda_1 .
 \end{split}                                                          \tag{1}
\]
The first two estimates hold at every integral twist. In all three the error is independent of the largest slope magnitude, the twist and the flat line. A flag may always be chosen for any specified finite set of bundles and twists at once. Constants depend only on the fixed geometry and ranks.

## The two surface estimates

Use the individual factors in [the plane proof](PLANE_DEFECT.md), taking the projection to \(\mathbb P^4\) to identify \(Y,S\) with preimages of general linear sections. Use the slope list of \(E(t)\), which is just the original list shifted by \(t\). Twisting by a line does not change \(D\). On the plane the index difference for the list of split lines from the separate factors is \(v_S D+O(1)\). The outer cohomology dimensions are bounded from above by the corresponding split dimensions. From the Euler equality the total drop of the two outer dimensions plus the actual middle dimension is exactly this difference. This proves the second estimate and bounds the error for using the split dimension for the first.

For a plane line of degree \(a\),
\[
                    h^0(\mathcal O(a))=\tfrac12(a+3/2)_+^2+O(1).
\]
For a factor of slope \(\lambda\) its \(H^4\) line degrees per rank have mean \((\lambda+t)/e-(k_X/e+5)/2\), with absolute deviations bounded by a fixed constant, where \(K_X\equiv k_X\theta\). Adding \(3/2\) to the mean gives \((\lambda+t-k_S/2)/e\) since \(k_S=k_X+2e\). The error made by replacing the shifted degrees by their mean in the sum of positive-part squares is bounded by the sum of the squared deviations. Indeed the derivative of \(x_+^2\) is Lipschitz with constant two, and the linear errors sum to zero. This proves (1) on \(S\). Keeping the canonical shift matters for a uniform bound as the levels grow.

## The negative end on the threefold

Here are details for the passage from \(X\) to \(Y\). Use the fixed projection and a general line in the flag hyperplane. The means for the successive slope factors on \(Y\), each repeated \(H^4\) times per rank, have the same shift as on \(X\) because \(K_Y=(K_X+H)|_Y\). They are majorized by the actual splitting on the line. Indeed at the end of each factor the prefix is the degree of the restriction of a subsheaf coming from the pushforward of the filtration. The prefix is bounded by the corresponding sum of top line degrees. Between consecutive ends use concavity. The actual splitting is majorized by the concatenation from the factors on \(X\), as in [the defect return](DEFECT_RETURN.md). Comparing top values and sums of squares, canceling equal means, proves
\[
               \mu_{\max}(E|_Y)\le\lambda_1+O(1),\qquad
                        D(E|_Y)\le D+O(1).
\]
The second numerical character in the definition of the defect is unchanged under restriction with the polarization and the corresponding normalization. The genericity of the line inside the chosen hyperplane is sufficient for the finitely many restrictions of sheaves used here.

Use [the extension estimate](DEFECT.md) on \(Y\). The same proof applies, since the degree unit \(1/16\) is valid there by weak Lefschetz, and Bogomolov and Hodge index are used against one more polar power on a threefold. Thus first cohomology of \(E|_Y(t)\) vanishes for \(t\le-\lambda_1-C(1+D)\). For the remaining twists in the range of (1) use steps of \(e\) toward the requested twist with the same flat factor. Each step contributes at most \(O(1+D)\) by the surface estimate. This proves the last line of (1).

[Check 300](receipts/300_surface_profile.json) checks the shift, the sum of square errors on crossing zero and the negative-tail sum. [A reflected section count](REFLECTED_DIVISOR.md) uses the uniformity for two arbitrarily separated arguments.
