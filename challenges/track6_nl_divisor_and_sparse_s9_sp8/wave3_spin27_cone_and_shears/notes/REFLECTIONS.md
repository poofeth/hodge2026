# Additional restrictions for real reflections

If the real symmetric slopes in [the layer calculation](LAYER_MASSES.md) give nonzero equality, there must be **at least 3,708 distinct subspaces**. On the first and penultimate layers the unoriented lines, taking normals on the latter, are weighted spherical 4-designs after antipodal symmetrization. Each line has mass at most \(10/9\) when the bottom mass is one. The conclusions allow arbitrary matrix loops. They also apply under the full character horizontality supplied by [the dense-direction argument](DIRECTIONS.md).

## Scalar moments in all degrees

Use the notation \(G,V_k,\alpha_k\) of [the minor calculation](MINORS.md), including the definition of \(\alpha_4\) by averaging the color action. Write \(S=c(2P_U-I_8)\) in the units with \(\alpha_1=1\). Since \(\mathbb E\operatorname{tr}(G^2)=384\), we have \(c^2=48\). Reverse the sign and complement all subspaces if necessary.

The sum of squares of all order \(k\) minors of \(S\) is \(48^k\binom8k\), by orthogonality on the exterior power. This sum is invariant under color, so these equations determine every scalar coefficient. The [integer Wick calculation](../verify_18_reflections.py) gives the corresponding Gaussian sums, from order zero to order eight,
\[
 1,\ 384,\ 59136,\ 4730880,\ 212889600,\ 5449973760,\ 
 76299632640,\ 523197480960,\ 1307993702400 .
\]
The ratios give
\[
             \alpha_k=\prod_{j=0}^{k-1}\frac{12}{12-j}.
\]
In particular the upper endpoint of [the fourth character bound](FOURTH.md) is obligatory here.

On the space of all minor polynomials of every order, the color-averaged moment Gram therefore agrees with the Gram of
\[
                    \sqrt{12/Y}\,G,\qquad
                Y\sim\operatorname{Gamma}(13,1)
\]
with \(Y\) independent. Indeed the density is \(y^{12}e^{-y}/12!\) for \(y>0\), whose negative moments give exactly the displayed ratios. Odd moments here are zero and the products tested have degree at most 16. This probability law has full support, so the Gram is positive definite on the 4,862-dimensional space of independent minor polynomials. This is an equality on the specified products of minors. It does not determine expectations of arbitrary polynomials of the same degrees.

## Separating the layers

The maximal minors of the vertical stack of \(I,S/c\) span precisely the whole minor space. Make the invertible change of the 16 row coordinates to the stack
\[
                         \binom{(I+S/c)/2}{(I-S/c)/2}.
\]
This change commutes with the spatial orthogonal action. A maximal minor with \(k\) rows selected from the first half and \(8-k\) from the second is zero on every reflection except those with \(\dim U=k\). Indeed those two blocks are complementary orthogonal projections. The subspace of minor polynomials for this row count is color-isomorphic to \(V_k\). In detail, the change takes graphs of symmetric matrices to Lagrangian planes for the same symplectic form up to scale. Where the second block is invertible, normalizing that block to the identity makes the first block a symmetric matrix varying over an open set, by the inverse fractional linear map. A common determinant factor then leaves exactly the relations of the \(k\)-minors. These spaces form a direct sum, since all 4,862 dimensions are accounted for. At a reflection the entries of this layer, up to sorting signs, are products of two Plücker coordinates of the unit volume vector of \(U\).

The color-averaged Gram is positive definite on each such subspace. To pass back to the original list, restrict within each layer to color spins 0 and 1 and to a common two-space in every copy of spin 2 as in [the harmonic quartic argument](MINORS.md). All pairings on that restriction agree with the average. This works after the row change because it commutes with color, and the only possible errors are linear in a single spin-4 vector and a single spin-8 vector. Hence the evaluations at the original atoms of the layer must have rank at least the dimension of the restriction.

| Layer | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Distinct subspaces required | 1 | 36 | 276 | 896 | 1,290 | 896 | 276 | 36 | 1 |

The layers are disjoint. The sum is 3,708. If the actual middle character is color invariant, all 4,862 dimensions are required.

## The line mass

The products of four coordinates of a unit first-layer vector \(v\), extended by zero to other layers, belong to the Gram just considered. The same holds for a last-layer normal. Each character in the original list is invariant under the compact spatial brackets \(C_i C_j\) for \(1\le i<j\le5\), by the lowering equations and reality. So the fourth moment of either layer is invariant under these brackets. One may instead use the color-averaged moment here because the first-layer space has only spins 0 and 1.

There is only one invariant quartic on the spatial eight-space. For a direct check, [18](../receipts/18_reflections.json) computes the joint action of the ten brackets on the 330 monomials. Its kernel modulo 1009 has dimension one, an upper bound in characteristic zero, and \(|z|^4\) is invariant. Trace twice with the Euclidean metric using total layer mass 40. Thus
\[
               \sum_v p_v(v^t z)^4=\tfrac32 |z|^4 .
\]
This gives the stated design, including the second moment \(5I_8\) by contraction. For a fixed unit \(u\), sum the square of \((10(u^t v)^2-1)/9\). The answer is \(10/9\). Since the value at \(u\) is one, this bounds its mass.

On \(E_8\) in the [primitive model](LAYER_MASSES.md) at least one ray has primitive squared length at least four by the plane-angle test. Its mass is at least \(16/(h m_0)\), hence \(h m_0\ge72/5\). If this product is integral it is at least 15. This uses the angle obstruction in addition to the fourth moments. It does not impose an upper bound on multiplicities.
