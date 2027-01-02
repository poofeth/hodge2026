# A nonreduced curve alone cannot remove the positive row

In [the rank-two presentation](OPEN_TWO.md), keep the smooth surface \(S\) but allow the singular curve \(C\) cut out by the last row on it to be **any effective Cartier divisor of the required class**. It may have arbitrary multiplicities and singularities. The positive line still survives on the complement through order \(\lceil h/2\rceil\) of any length \(h\) deformation, and in every actual formal deformation. Here the scale \(a\) is sufficiently large for the fixed central \(V_0\), as in [the square calculation](OPEN_SQUARE.md). The local observation that nonzero nilpotents can have zero square does not by itself produce a global deformation.

## A criterion on the surface

Use a smooth fourfold \(X\) as before, a reduced local complete intersection surface \(S\subset X\), and a positive polar line \(L\). Write \(N=\det N_{S/X}\). Suppose a rank-two reflexive sheaf \(F\) fits into
\[
                    0\to L\to F\to I_S L^{-1}\to0.                    \tag{1}
\]
Its extension gives an element \(w\in H^0(S,N L^2)\) by local duality for the two equations of \(S\). Suppose \(w\) is a nonzerodivisor on \(S\), with zero divisor \(C\), and put \(U=X\setminus C\). Assume
\[
 \begin{gathered}
   H^1(X,\mathcal O_X)\longrightarrow H^1(X,F L^{-1})
                    \text{ is onto},\\
   H^1(S,L^{-2})=0,\qquad H^0(S,N L^{-2})=0.                          \tag{2}
 \end{gathered}
\]
Then the line in (1) survives on \(U\) to the order just stated, with the same freedom to change the flat part. For the proof we use that \(L\) extends and the corrections by \(H^1(X,\mathcal O_X)\) are available from flat lines on the abelian family.

Indeed lift its section successively on the open. At an order \(j\) with \(2j<h\), the obstruction is \(\eta\in H^1(U,F L^{-1})\) in notation for the central restrictions. Its local images on the curve assemble to
\[
       \lambda\in H^0(X,R^1j_*(F L^{-1}|_U))
                        =H^0(C,N|_C),                                 \tag{3}
\]
where in this display \(j\) denotes the open immersion. To see the equality, use (1) of [the open extension proof](OPEN_RETURN.md) and the determinant identification \(F^\vee=F\). Dualizing (1) gives
\[
             \mathcal Ext^1_X(F,\mathcal O_X)
                   =\operatorname{coker}(L^{-1}\xrightarrow{w} N L)
                   = N L|_C .
\]
The map factors by restriction to \(S\). The extra twist in (3) removes \(L\).

In a local frame the sheaf is the cokernel of the column \((f,g,z)^t\) for the equations \(f,g\) of \(S\) and a lift of \(w\), up to signs and permutation. The three form a regular sequence. The [local square identity](OPEN_SQUARE.md) therefore gives \(\lambda^2=0\) in \(H^0(C,N^2|_C)\). The identity required regularity of the sequence. Only the earlier conclusion that a local square detects the class used reducedness of the curve.

But \(\lambda\) lifts to \(v\in H^0(S,N)\) by the second condition in (2) and
\[
                     0\to L^{-2}\xrightarrow{w}N\to N|_C\to0 .
\]
Hence \(v^2=w u\) for some \(u\in H^0(S,N L^{-2})\). This space is zero by (2), so \(v=0\) by reducedness of **the surface**. Thus \(\lambda=0\). By the low-degree sequence of \(j_*\), \(\eta\) comes from \(H^1(X,F L^{-1})\). The first condition in (2) lets us cancel it by changing the line lift. This proves the assertion by induction. There is no requirement that the surface or \(w\) deform along the given deformation of the open bundle.

For an actual formal family the compatible map of the line gives a map to the stabilized extension in [the open return](OPEN_RETURN.md). At each finite order its local sections are in the stable images since they lift to all orders. Algebraize. The central stable image is a subsheaf of the reflexive \(F\), so is torsion free. Openness of torsion freeness and the nonzero map give the generic lower bound on slope.

## All positive column gaps

Here is why (2) holds for the presentation, more generally than the particular integers. Let the rank of \(V_0\) be \(r\ge3\), with trivial determinant. Take positive integers \(d_i\), \(1\le i\le r-1\), \(s=\sum d_i\), and \(p>0\) with
\[
                   2p^2=s^2+\sum d_i^2,\qquad u=p+s .
\]
Use the sequence (1) of [the rank-two construction](OPEN_TWO.md) with middle term \(V_0(-u)\oplus L,\ L=H^p\), and source \(\bigoplus_i H^{-u-d_i}\). The surface from projection to the first row is assumed reduced of expected codimension with rank never dropping by two. Thus
\[
         0\to\bigoplus_i H^{-s-d_i}\to V_0(-s)\to I_S\to0 .           \tag{4}
\]
Keep the ratios of the integers and take a sufficiently large common scale for the fixed \(V_0\). The first condition in (2) follows from the resolution of \(F L^{-1}\) and negative twist vanishing as in [the original row test](OPEN_SQUARE.md). For \(H^1(S,L^{-2})\) use (4) twisted by \(-2p\), which gives \(H^2(X,I_S(-2p))=0\) by duality and Serre vanishing. The divisor restriction sequence for the ideal gives the required vanishing.

Finally dualize (4) and twist by \(-2p\) to obtain
\[
   0\to H^{-2p}\to V_0^\vee(s-2p)
      \to\bigoplus_i H^{s+d_i-2p}\to N L^{-2}\to0 ,
\]
with the last term pushed from \(S\). Every exponent before it is strictly negative. In fact
\[
                 4p^2-(s+d_i)^2=(s-d_i)^2+2\sum_{j\ne i} d_j^2>0.    \tag{5}
\]
There are at least two positive gaps. Vanishing in degrees zero, one and two at the relevant terms gives the last condition in (2). For the original integers the two rightmost line exponents before the surface term are \(-2a,-a\).

There is a useful converse interpretation. If in (1) the surface is integral, the first two conditions of (2) hold and the line is lost in a formal deformation on the open, then some nonzero section of \(N L^{-2}\) is necessary. Such a section itself gives an extension
\[
                         0\to L^{-1}\to F'\to I_S L\to0
\]
on the central fourfold, with determinant and second character unchanged. Indeed the obstruction to realizing the prescribed local class lies in \(H^2(X,L^{-2})=0\) by duality and Kodaira vanishing. The column calculation gives a reflexive sheaf, locally free away from the zero divisor of that section. This does not imply the new extension lifts over the period jets. That requires a lift of the section as well.

[Check 264](receipts/264_row_rescue.json) tests the strict identity, the small twists of (4), and the need to use the surface to rule out nilpotents on the curve.
