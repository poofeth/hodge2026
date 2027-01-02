# Rational and irrational limits of polar twists

On \(B=E_i^{16}\) consider three-term complexes \(P_l\), in degrees \(-1,0,1\), forming a bounded family of perfect complexes in the sense of [the Fourier proof](FOURIER_LEVELS.md). Allow arbitrary growing ranks of the displayed terms. Suppose the terms have polar exponents tending uniformly to the same real number \(\lambda\), in the following precise sense.

On a common multiplication cover for each \(l\), the terms admit the small push description of [the interpolation proof](SMALL_PUSH.md), including sums, extensions and summands. Allow rational polar twists made integral on the cover. We count exponents downstairs, dividing powers on the cover by the square of its multiplier. For each building block the polar exponent \(v\) satisfies
\[
                   |v-\lambda|+\text{coresolution bound}\le\delta_l,
                           \qquad \delta_l\longrightarrow0.            \tag{1}
\]
The bound for the untwisted block refers to both the block and its dual, as in that proof. It is enough to have this description on the cover, including for any nontrivial descent of the blocks.

Then the following holds for all sufficiently large \(l\).

* If \(\lambda\) is irrational, \(\operatorname{ch}(P_l)=0\) in rational cohomology.
* If \(\lambda\) is rational,
\[
     \operatorname{ch}(P_l)=e^{\lambda\theta}(r_l+c_l+\eta_l),
                         \qquad T(\eta_l)\succeq0,                    \tag{2}
\]
where \(r_l\) is the signed rank, \(c_l\) is the corrected first character and \(\eta_l\) has codimension two. After clearing the shift by a fixed cover, the negative Fourier transform of the corrected degree-two component is an effective surface class or zero.

Thus shrinking intervals of twists have a restriction even when their denominators are unbounded. A nonzero polar square can occur in \(\eta_l\) in (2). Replacing a cluster of distinct twists by their limit in a signed rank sum would lose this term.

## Three elliptic coordinates

Write \(h_j\) for the pullback of the origin on elliptic coordinate \(j\). For \(q\in\mathbb Q^{16}\) take multiplication by \(m\) with \(m^2q_j\) integral, pull back the complex, twist by the external line with degrees \(m^2q_j\), and use a general flat twist. Write \(a^u(P_l,q)\) for the dimension of cohomology in degree \(u\) divided by \(m^{32}\). These numbers are independent of the cover. Indeed passing to a further multiplication cover sums the twists by all kernel characters. The minimum dimension holds on a dense open of the dual torus and one can intersect its finitely many translates. A general flat line upstairs is also obtained from downstairs, by surjectivity of the dual isogeny.

On every fixed compact box of \(q\)'s the functions \(a^u\) are uniformly Lipschitz, with constant depending on the bounded family. Here is an elementary verification.

* On the product of any \(d\) remaining factors, restrictions to coordinate fibers are bounded perfect complexes. Proper base change for the families, or derived restriction followed by stratification in the parameter and fixed coordinates, gives this statement. Their cohomology sheaves form bounded families as well. For each such sheaf take \(d+1\) steps of a resolution by sums of negative polar lines, with bounded ranks and exponents by successive uniform generation. The final kernel in degree \(-d-1\) cannot contribute to total cohomology in nonnegative degree. After multiplication pullback and the indicated twists the line terms have cohomology at most \(C m^{2d}\) by the elliptic formula and Kunneth, even with arbitrary flat twists. The same bound follows for the cohomology of the original complexes, with one constant on the box.
* To add \(1/m^2\) to one entry of \(q\), use the section of the degree-one line on that elliptic factor. Its cone acts by derived restriction to a coordinate fiber with a twist. The pullback restricted there is multiplication pullback on the remaining fifteen factors of a restriction of the original complex. The long exact sequence bounds the absolute change in dimension by \(2C m^{30}\). Use a common general flat twist for the two endpoints. Division and iteration prove the asserted Lipschitz bound on rational inputs.

If all \(q_j+\lambda\) have absolute value greater than \(\delta_l\), let \(k\) be the number of negative ones. Then
\[
                  a^u(P_l,q)=0\quad\text{unless }k-1\le u\le k+1.      \tag{3}
\]
In fact after clearing the covers, every line in each twisted coresolution has precisely \(k\) negative degrees and no zero degree. Cohomology below \(k\) vanishes on each block by the coresolution. Duality gives the upper bound using the dual coresolution. This passes to extensions and summands. The interval in (3) allows the three complex degrees.

By boundedness there are only finitely many characters, so fix one occurring infinitely often, and pass to that subsequence. Put \(p(q)=\int_B\operatorname{ch}(P_l)\exp(\sum q_j h_j)\), the common rational multi-affine polynomial. It is the alternating sum of the \(a^u\), by Riemann-Roch. On any three chosen axes approach \(q_j=-\lambda\) simultaneously from both sides by rational coordinates. Keep all other coordinates fixed rationally away from the wall. For any fixed pair of approximations take \(l\) sufficiently large that (3) applies to both. The intervals of possible degrees differ by three and are disjoint. Each cohomology dimension on one side is therefore bounded by the uniform Lipschitz estimate times the distance to the other side. Letting this distance tend to zero gives
\[
                          p(q)=0
           \quad\text{whenever three }q_j\text{ equal }-\lambda .     \tag{4}
\]
Continuity of the polynomial suffices for all remaining coordinates. Two simultaneous changes would leave one common degree.

Expand the polynomial in \(q_j+\lambda\). By (4) a monomial must involve at least fourteen distinct coordinates. Substitute \(q_j=x+u_j\). The coefficient of the product of any \(s\le2\) distinct \(u_j\)'s is a rational polynomial in \(x\) of degree at most \(16-s\) with a root of multiplicity at least \(14-s\) at \(-\lambda\), unless it vanishes. If \(p\ne0\), at least one such coefficient is nonzero. Here is the recovery argument.

Write \(a_{ij}\) for the coefficients of monomials missing the pair \(i,j\), and \(b_i,c\) for those missing one or zero variables, in the shifted variables. At degree fourteen the pair derivatives give \(\sum_{k,l\notin\{i,j\},\, k<l}a_{kl}\). If all these vanish, summing over pairs gives \(\binom{14}2\sum a_{kl}=0\). Summing over pairs containing \(i\) now gives \(13\sum_{k<l,\,i\notin\{k,l\}}a_{kl}=0\), so every row sum vanishes. Inclusion and exclusion then give \(a_{ij}=0\). At degree fifteen the first derivatives give \(\sum_{j\ne i}b_j=0\), forcing every \(b_j=0\). The leading term gives \(c=0\). This proves injectivity. For irrational \(\lambda\) a nonzero rational polynomial with the indicated root would have degree at least \(2(14-s)>16-s\), or be impossible for a transcendental root. Hence \(p=0\).

This proves vanishing for all the diagonal tests. Apply the proof also after pullback by any integral Gaussian matrix which is a positive integer \(m\) times a rational unitary matrix. The limiting exponent and the errors are multiplied by \(m^2\), as follows from pulling back the polar lines in the coresolutions. These pullbacks preserve boundedness for each fixed matrix. Rational unitary matrices are dense by the Cayley transform on skew-Hermitian matrices. Unitary diagonalization and continuity now give vanishing of the pairing with every exponential of a Hermitian form. Products of such forms span all the \((k,k)\) spaces after complexification. By duality this proves the irrational assertion for the fixed character, hence eventually for the sequence.

## A rational limit

When \(\lambda\) is rational, take a fixed multiplication by \(m\) with \(m^2\lambda\) integral, and remove \(\Theta^{m^2\lambda}\) from the pulled-back complexes. They are still bounded. The vanishing in (3) for small positive and negative scalar twists is exactly what the two Serre probes in [the Fourier proof](FOURIER_LEVELS.md) use. Choose the probes once for the bounded family and then take \(l\) with \(m^2\delta_l\) strictly less than the reciprocal probe degree. As there, the transform has support of dimension at most two, with surface components only in degree 15. Thus the corrected characters above codimension two vanish and the corrected second has the stated sign. The Fourier character in codimension fifteen can survive, so the first character is retained. The positive scale from the fixed cover does not change the sign. This proves (2).

[Check 192](receipts/192_real_levels.json) counts the sign changes, tests the normalized elliptic dimension bounds and the rational probe thresholds. It includes the two-coordinate overlap and the failure of scalar twists alone.
