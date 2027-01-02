# A finite order extension across curves

Use [the open-set notation](OPEN_RETURN.md). Suppose a bundle \(W_h\) is given on the complement of a subset of codimension at least three in the length \(h\) fourfold jet. The central reflexive extension is \(F\). There is a number measuring its defect along curves,
\[
       L=\sum_C \deg_H C\ 
           \operatorname{length}_{\mathcal O_{X,C}}
                   \mathcal Ext^1_X(F^\vee,\mathcal O_X)_C,             \tag{1}
\]
where \(C\) ranges over the irreducible curves of the support and the subscript indicates the generic stalk. Here \(H\) is any fixed very ample line. Then for some
\[
                     h'\ \ge\ \left\lceil h/(L+1)\right\rceil          \tag{2}
\]
the given bundle at order \(h'\) extends as a flat coherent sheaf on the fourfold jet **away from finitely many points**. This sheaf is perfect. Its restriction to the original open is the prescribed one. The extension need not coincide with the full pushforward at the same order.

## A finite interval of unchanged obstructions

For \(l<h\), form the increasing subsheaves
\[
            I_l=\operatorname{im}(E_l\to Q_1)\subset Q_1
                 = R^1j_*W_1,\qquad I_0=0
\]
as in [the stabilization argument](OPEN_RETURN.md). Work first at the generic points of all support curves, using the same indices for all of them. By (1) of that argument the sum of the lengths of \(Q_1\) at those stalks is at most \(L\). There are thus at most \(L\) changes among the \(h\) terms. One constant interval \(p,\ldots,p+h'-1\) has length at least (2). The differences on this interval are supported at finitely many points, which we remove. This includes the case \(L=0\).

For \(1\le j\le h'\) set
\[
                     B_j=\operatorname{im}(E_{p+j}\to E_j).
\]
These maps are defined since \(p+h'\le h\). The transitions \(B_{j+1}\to B_j\) are onto for \(j<h'\). In fact a section representing an element of \(B_j\) has obstruction for the next lift in \(I_{p+j}=I_p\). Cancel it locally by subtracting a section coming from \(x^j E_p\), without changing the order \(j\) image. If \(p=0\), the obstruction is zero already. For \(j+k\le h'\), the kernel of \(B_{j+k}\to B_j\) is \(x^j B_k\). Lift a local representative to \(E_{p+j+k}\) and use its zero reduction at \(j\) to divide by \(x^j\) there, giving an element of \(E_{p+k}\). This is left exactness of pushforward of the exact kernel sequence on the open. Conversely any such product is in the kernel. Thus the graded pieces are all \(B_1\) by multiplication and \(B_{h'}\) is flat over the Artin base.

A flat coherent sheaf on the smooth family over this Artin base is perfect. Lift a free resolution of its central restriction at a local ring. Successive kernels remain flat over the base and the last free module lifts by Nakayama and flatness. This proves (2).

## A fourth-power bound on the defect

Keep \(c_1(F)=0\), the rank \(r\) fixed, and the degree of its second character fixed. With \(M=\mu_{\max,H}(F)\) normalized by \(\int_X H^4\), one has
\[
                           L=O((1+M)^4).                              \tag{3}
\]
This estimate needs neither the higher Chern classes nor reducedness of the singular scheme.

Take a general hyperplane threefold \(T\) in the system of \(H\). Write \(D=F|_T\), which is reflexive with at most isolated singularities. Indeed a general hyperplane avoids the finite set of projective dimension two for the reflexive sheaf on \(X\). On its complement a locally free resolution of length at most one restricts to an exact resolution, and the nonfree locus on the threefold is finite. The depth criterion gives reflexivity. Use this also for \(F^\vee\). The restriction of the dual equals \(D^\vee\) by reflexivity. Restricting the resolution of \(F^\vee\) now shows
\[
                       L=\operatorname{length}
                             \mathcal Ext_T^1(D^\vee,\mathcal O_T).
\]
Indeed the hyperplane avoids isolated components and embedded points and meets the supporting curves in their degrees. Equivalently the difference of the Hilbert polynomial of the Ext sheaf is its leading coefficient.

Use Riemann-Roch on the smooth threefold and write \(c=\operatorname{ch}_2(D)\). Then
\[
     L=\chi(T,D)+\chi(T,D^\vee)-
                \int_T \left(2r\,\operatorname{td}_3(T)
                              +2c\,\operatorname{td}_1(T)\right).     \tag{4}
\]
The derived dual of \(D^\vee\) has class \(D\) minus its first Ext of length \(L\). The odd characters of \(D^\vee\) cancel those of its derived dual. This proves the sign and the identity. The integral is fixed since \(K_T\) is numerically proportional to \(H|_T\).

We bound both Euler characteristics from above. Take a further general smooth surface \(S\subset T\) and then a general curve in it, in the same polar unit. Write \(G=D\) or \(D^\vee\). The slope spreads on this flag are \(O(1+M)\) by [the one-step inequality](VANISHING.md) for torsion-free sheaves and the fixed discriminant. In rank \(r\) it changes a squared bound \(R\) to \(rR+4|\delta|\) with \(\delta=\int_X c_2(F)H^2/\int_X H^4\). The initial spread is at most \(rM\) since the slope is zero. The surface restriction is a bundle since the general surface misses the original singular curves. Choose \(q=O(1+M)\) large enough to bound the absolute slopes and the constants \(q\) in [the surface estimates](SLOPE_COST.md) for either choice of \(G\). They give
\[
        h^0(S,G|_S(j))\le U=O(q^2)\quad(-q\le j\le q),\qquad
        \sum_{j>0}h^1(S,G|_S(j))\le B(B+2q),\quad B=O(q^2).
\]
For the dual restriction the rank and second number are the same. By summing the restriction sequences from the threefold, starting at zero sections at twist \(-q-1\), we have \(h^0(T,G)\le(q+1)U\). In the other direction
\[
           h^2(T,G(j-1))\le h^2(T,G(j))+h^1(S,G|_S(j)).
\]
Sum up to eventual vanishing to get \(h^2(T,G)\le B(B+2q)\). Since \(\chi\le h^0+h^2\), (4) proves (3).

[Check 262](receipts/262_finite_image.json) tests the sharp interval count, the flat kernels before the final jump and the threefold signs. [The return with a rate](OPEN_RATE.md) uses the extra codimension gained by (2).
