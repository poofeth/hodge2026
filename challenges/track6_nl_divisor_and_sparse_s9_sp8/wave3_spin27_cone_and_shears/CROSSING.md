# Integral scaling for one parameter killed by an ideal

Let \(A\) be a Noetherian local algebra over \(\mathbb Q\) with infinite residue field, \(I\) an ideal, and \(C=A/I\). Write
\[
                      P=A[T]/(TI)= A\times_C C[T].
\]
Let \(X\) be projective and flat over \(A\), of relative dimension at most three. Denote base changes by subscripts. If
\[
 \delta\in K_0(X_P),\qquad
                 \delta|_{X_A}=0,\qquad\delta|_{X_{C[T]}}=0 ,
\]
then for every integer \(n\)
\[
                       (T\mapsto nT)^*\delta=n\delta .               \tag{1}
\]
The equality is in ordinary integral algebraic K-theory. The statement allows nilpotents in \(A\) and arbitrary \(I\). Below we use it on a hyperplane in a relative fourfold. [The application](SMALL_DIVISOR.md) uses the dimension bound.

## The calculation on affine pieces

For an affine open of \(X\) with algebra \(E\), set \(J=IE,\ D=E/J\). Its base change has algebra \(U=E[T]/(TJ)\). Compare the four rings \(U,E,D[T],D\) using restriction at \(T=0\) and reduction modulo \(J\). The ideal of positive powers in \(U\) maps isomorphically to \(TD[T]\). This is an excision square of rings, where we measure the failure of excision by taking the total homotopy fiber after applying each theory.

For these rational algebras the natural map from the K-theory fiber to the negative cyclic fiber is an equivalence, and the latter is equivalent to the suspension of the ordinary cyclic fiber. This follows from [Cortinas, Main Theorem 0.1 and Corollary 0.2](https://arxiv.org/pdf/math/0111096#page=1), including the assertion of unique divisibility in Theorem 0.1. The maps are the Chern character and the connecting map in the periodic cyclic sequence. They are natural maps of spectra. The periodic fiber is zero by excision. In particular the degree \(i\) group is computed by the degree \(i-1\) homology of the ordinary cyclic fiber, with no discarded torsion.

Use the cyclic chains over \(\mathbb Q\), namely tensors of length \(j+1\) modulo signed cyclic rotation with sign \((-1)^j\). The boundary combines adjacent slots with alternating signs and includes the last with the first. This model follows by taking the homology in the periodic rows of the cyclic bicomplex, since averaging over each cyclic group kills its higher homology in characteristic zero. At chain level the total fiber can be taken as the kernel of the two restrictions. Indeed the restriction to the ordinary pullback of the two chain spaces is surjective in each degree. Split \(E\to D\) linearly over \(\mathbb Q\) and use
\[
                             U=J\oplus D\oplus TD[T]
\]
as vector spaces. The kernel is the span of words containing both a \(J\) slot and a positive-power slot. This description is independent of the linear splitting. We call such chains mixed in this proof.

Give a word weight \(w\) equal to the sum of powers of \(T\). This is a direct grading of complexes, natural on the affine intersections, and the scaling map acts by \(n^w\). There is no mixed chain of degree zero or weight zero. We claim that the mixed homology in degrees one and two has **only weight one**.

Fix \(w\ge2\). Write \(j\in J\) and \(b\in D\). A mixed one-chain \((j,T^w b)\) is the negative boundary of \((j,T,T^{w-1} b)\). For degree two work modulo mixed three-boundaries.

* A word with one positive slot has, up to rotation, form \((j,T^wb,a)\) or \((j,a,T^wb)\) with \(a\in E\). Split the power into \(T\) and \(T^{w-1}b\) and take the boundary of the four slots. All other terms have two positive slots or vanish, since \(JT=0\).
* A word with two positive slots has form \((j,T^rb,T^{w-r}c)\). For \(r>1\) the boundary of \((j,T,T^{r-1}b,T^{w-r}c)\) reduces it to \((j,T,T^{w-1}bc)\). For \(r=1\), use the boundary of \((j,T,\widetilde b,T^{w-1}c)\) for any lift \(\widetilde b\in E\). This gives the same reduction.

Thus all classes of two-chains modulo boundaries are represented by sums of \((j,T,T^{w-1}b)\). Their boundary is the negative of the corresponding sum of \((j,T^w b)\). In degree one the mixed weight-\(w\) space is exactly \(J\otimes_{\mathbb Q}D\), by putting the \(J\) slot first. A zero boundary means that the corresponding sum of tensors is zero, and the chosen representative in degree two is then zero as well. This proves the claim. In particular we have controlled the actual maps under scaling, not just the dimensions of the groups.

## Descent in dimension three

Choose four sections of a sufficiently ample relative line with no common zero. Choose them on the center from a generating space for the relative embedding and use properness over the local base. The complements form a cover by four affine opens with affine intersections. Use this same cover after each base change. By Zariski descent of nonconnective K-theory the total fiber on \(X\) is obtained by the finite Cech calculation of the affine fibers. Use the natural equivalences above on that diagram. A weight at least two has zero homotopy groups through degree three on every intersection. Its contribution to degree zero of the total fiber is therefore zero, since the cover has Cech degrees only zero through three. In dimension at most one the entire degree-zero fiber group vanishes by the same argument with two opens. The chain grading ensures there is no extension of distinct weights to check in this calculation.

Finally \(K(X_{C[T]})\to K(X_C)\) has a section by pullback. Hence the degree-zero group of the homotopy pullback of the other three corners injects into the two ordinary degree-zero groups. Our class belongs to the image of the total fiber. This proves (1).

## The fourfold correction

Let now \(X\) have relative dimension four with a relatively very ample line \(H\), and choose a relative hyperplane \(D_0\) flat over the base. For example choose a section regular at the smooth integral center. Use \(x=[H^{-1}]-1\). For \(\delta\) with the same two restrictions zero,
\[
             x\delta=-[\,\mathcal O_{D_0}\,]\delta
\]
is the negative pushforward of the restricted class. Thus for every \(j\ge1\),
\[
                        n x^j\delta=x^j(T\mapsto nT)^*\delta .       \tag{2}
\]
For \(j\ge3\) both sides are zero if successive relative regular cuts down to dimension one are available, as they are on the smooth fourfolds here. We only need (2). In particular for any integer \(u\),
\[
 [H^{-u}]\delta=\delta+
          \sum_{j=1}^4 x^j\big(T\mapsto\tbinom uj T\big)^*\delta .     \tag{3}
\]
Use \(x^5=0\) by [the relative Koszul calculation](FLAT_CORRECTION.md). Large integer coefficients have been absorbed into the parameter. When \(\delta\) is a difference of two bounded presentations at the center and \(T\) is specialized into the maximal ideal annihilated by \(I\), the right hand side still has a bounded presentation. No factor \(u\) is left in the ranks or central polar twists. The use of a hyperplane in (2) is essential to this proof.

[Check 148](receipts/148_crossing.json) takes \(E=\mathbb Q[y]/y^a\), \(D=\mathbb Q[y]/y^b\), with four pairs of exponents. It computes the signed cyclic coinvariants and boundary ranks in 16 cases. With \(a=2,b=1\) it finds a weight-two class in degree **three** of mixed cyclic homology. This last class lies beyond the range used in (1). The checks include a wrong cyclic boundary sign and both signs of the twisting exponent.
