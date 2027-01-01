# Lifting a divisor that can depend on the cuts

This completes [the surface scheme estimate](SLICE_LENGTH.md). We have a fixed smooth fourfold \(X\), a very ample \(H\), and \(A=NH\). A very general complete intersection \(S\) of two members of \(|A|\) has a divisor \(Y_S\) with
\[
            A|_S\,Y_S=qN^3,\qquad
            \operatorname{length}((T_s\cap S):Y_S)\le C_N .           \tag{1}
\]
Here \(s\) varies while \(N\) is fixed and sufficiently large. The constant \(C_N\) can be large, but is independent of \(s\). The divisor can be chosen after both cuts. We will lift it to a divisor \(Y\) on \(X\) with \(H^3Y=q\) and bound the degree of \(T_s:Y\). The argument uses no reducedness of \(T_s\).

## A bounded family independent of the cuts

For sufficiently large \(N\), restriction gives an isomorphism
\[
                             \operatorname{Pic}(X)\to\operatorname{Pic}(S)
\]
for very general \(S\). Here are details for our use. Apply the [monodromy argument for very general hyperplanes](SURFACE_LATTICE.md) one degree pair lower. The first cut preserves degree two by weak Lefschetz. On the second cut the vanishing part is irreducible under monodromy and has a nonzero \((2,0)\) part. Indeed \(K_S=(K_X+2A)|_S\). The space of sections of \(A|_S\) has dimension at least \(h^0(X,A)-2\) by the Koszul sequence and vanishing for \(-A\) in degree one. Multiplication by a nonzero section of \((K_X+A)|_S\) embeds it in the canonical space. This exceeds the fixed dimension of \(H^{2,0}(X)\) for large \(N\). Thus classes of divisors on a very general \(S\) have no vanishing part. As in the linked argument one can use the countably many relative Hilbert schemes of divisors, with either cut moving. This also treats differences of divisors.

Integral homology surjects onto \(H_2(X,\mathbb Z)\) by weak Lefschetz, and \(H_1\) is unchanged and free since \(X\) is itself a complete intersection in the product. Therefore the degree-two integral image is saturated. The integral \((1,1)\) theorem supplies the divisor classes upstairs, and the degree-one isomorphism identifies the two Picard varieties. This proves the assertion on line bundles.

Let \(M\) be the resulting line on \(X\). Its class satisfies \(H^3 c_1(M)=q\). There are only finitely many possibilities for this class, uniformly in large \(N\). For each member \(J\) of a basis of the numerical divisor lattice, take \(a\) with \(aH\pm J\) ample. Intersect their restrictions with \(Y_S\). After division by \(N^2\) this bounds \(|H^2Jc_1(M)|\) by \(aq\). The divisor intersection matrix is nondegenerate by Hodge index. This bounds the lattice coordinates, and the lines thus vary in a bounded family on \(X\).

Increase \(N\) from the outset so \(H^0(X,M)\to H^0(S,M|_S)\) is an isomorphism for all these lines. This is the Koszul sequence of the two cuts, with the required vanishings for \(M(-A)\) and \(M(-2A)\) in degrees zero through two by duality and uniform Serre vanishing. In particular \(Y_S\) is the restriction of some divisor \(Y\) in a fixed finite type family \(\mathcal Y\) on \(X\). One can use the projective spaces of sections over a finite stratification of the Picard varieties by the dimensions of the spaces. Write \(p\) for a bound for the dimension of \(\mathcal Y\). Neither that bound nor the family needs to change with \(N\).

## Multiplicity at a good point

Fix \(T=T_s\) and one irreducible component \(P\) of its reduced support. Work on the open set where \(P\) is smooth and disjoint from the other components. For a given \(Y\) with local equation \(f\), consider the two modules
\[
                         \mathcal O_T,\qquad \mathcal O_T/f\mathcal O_T .
\]
Filter each by powers of the ideal of \(P\), a finite filtration there. The quotients are coherent sheaves on \(P\), and are locally free off a proper closed subset of \(P\). At every point of this open set of freeness, **any** pair of local cutting equations transverse on \(P\) gives, for each module, the same length after cutting as its length at the generic point of \(P\). Indeed the equations form a regular sequence on each nonzero graded piece. Successively reducing the filtration by these equations preserves its exact sequences. Each resulting graded length is its rank on \(P\).

Subtract the two lengths. The difference is the length of the image of multiplication by \(f\), equivalently the length of the residual scheme. Thus at a good point the length of the residual in (1) is the generic length \(m_P(Y)\) of \((T:Y)\) on \(P\). This includes \(m_P(Y)=0\). The calculation avoids any interchange of a colon ideal with an arbitrary base change.

The bad points can be placed in a constructible subset of \(P\times\mathcal Y\) of fiber dimension at most one over each \(Y\). To see this for the second module, use the universal divisor and the finitely many quotients by powers of the ideal of \(P\). Stratify the parameter space by generic flatness and Noetherian induction so the successive graded quotients commute with passing to parameter fibers. Stratify further for flatness of these graded pieces over the parameter strata. The locus of failure of local freeness on the fibers is constructible, for example by the rank conditions of local presentations after stratifying for the generic ranks. For each \(Y\) it misses the generic point of \(P\). Include also the singular points and the intersections with other components, and do this for all components. For each fixed \(s\) this is a finite union.

## Uniformity when the divisor moves

Put \(r=p+1\). Take \(N\ge r\) and \(N^2\ge2p\) in addition to the previous choices. Evaluating sections of \(A\) at \(r\) distinct points of \(X\) has rank \(r\). For each point multiply \(r-1\) hyperplanes in the \(H\) embedding, each vanishing at one of the other points and missing the chosen point, and add any needed extra factors.

A pair of cuts with \(r\) distinct bad points for one \(Y\) belongs to an incidence family of dimension at most
\[
                          2\dim|A|+p+r-2r<2\dim|A|.
\]
In fact choosing \(Y\) costs at most \(p\) parameters and the bad points at most \(r\), while the two evaluations impose \(2r\) conditions. A very general pair therefore has **at most \(p\) bad points for any one divisor in the family**, including the one chosen using the cuts. This argument needs independence of values only. It does not require prescribing jets at the bad points.

The pair cuts each \(P\) transversely in \(N^2\deg_H P\) distinct smooth points away from the other components. At least half of these are good for \(Y\). Summing the lengths gives
\[
                 C_N\ \ge\ \frac{N^2}{2}\sum_P m_P(Y)\deg_H P
                    =\frac{N^2}{2}\deg_H(T:Y).
\]
This proves the required bound. The order of choices was to bound the line classes and the parameter dimension from \(q,X,H\), then fix \(N\), then apply [the Hilbert function proof](SLICE_LENGTH.md) for that \(N\) and large \(s\). No assumed upper bound for \(C_N\) as \(N\) varies entered the incidence count.

[Check 145](receipts/145_slicing.json) compares generic and special residual lengths in thickened planes, including two varying coefficients. It includes a case where reducing the support before taking the residual loses multiplicity 42. It also checks the incidence count and the interpolation condition.
