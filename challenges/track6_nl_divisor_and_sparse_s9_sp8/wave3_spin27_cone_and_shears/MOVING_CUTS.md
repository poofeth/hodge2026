# A normal bundle inequality from varying the cuts

Keep the hypotheses and notation of [the lattice calculation](SURFACE_LATTICE.md). Take the twelve cuts very generally in \(|t\Theta|\), \(t\ge6\). For a smooth connected surface \(S\subset X\) put
\[
 N=N_{S/X},\qquad H=\theta|_S,\qquad
  \delta=\frac{c_1(N)H}{H^2},\qquad R=\frac{c_2(N)}{H^2},\qquad
                             a=\frac{t}{t-1}.
\]
We will show that every such surface satisfying \(H D_i=H^2/16\) for all coordinate divisors satisfies
\[
       \delta\ge-a/8,\qquad
       R\le\delta^2+\tfrac{17}8 a\delta+\tfrac{33}{128}a^2 .           \tag{1}
\]
If \(c_1(N)\) is numerically zero the sharper upper bound is \(17a^2/128\). The hypotheses require no generation assumption on \(N\). They allow the cuts to be chosen once, independently of the surface.

By self-intersection, \(R=[S]^2/H^2\). If \([S]\) is horizontal in all seven directions, the coordinate degrees are as required and the [integral lower bound](SURFACE_LATTICE.md) gives \(R\ge5/13\). At \(\delta=0\) the right side of (1) is at most \(297/800\). On \(\delta\ge-a/8\) it increases with \(\delta\). Even at \(\delta=1/200,\ a=6/5\) it is strictly less than \(5/13\). Thus
\[
        \boxed{\quad [S]\text{ horizontal in all seven directions}
                         \ \Longrightarrow\ \delta>1/200.\quad}
\]
In particular a smooth connected zero surface in [the Pfaffian test](EXCESS.md) cannot itself be horizontal in all seven directions. That test still permits one direction to be missing. This calculation applies to smooth surfaces under the specified generality, not to a virtual difference of surfaces.

## What generates the normal bundle

Use the same Hilbert scheme argument as for the lattice calculation. At a very general tuple of cuts, infinitesimal variations of all twelve equations admit simultaneous lifts to deformations of the embedded surface. In detail, take a smooth stratum of the relative Hilbert scheme mapping smoothly to an open set of the parameter space and containing the given point. Infinitesimal lifts exist by surjectivity of the differential. Choose a linear right inverse. We can use the full vector spaces of equations by composing with the maps to the projective tangent spaces.

Enlarge the parameter space by simultaneous translations on \(B\). For these tangent directions use the actual translations of the surface and all its cuts. Write \(P\) for the resulting tangent vector space of parameters, \(\mathcal L=\Theta^t\), and \(M_{\mathcal L}\) for the kernel of the evaluation \(H^0(B,\mathcal L)\otimes\mathcal O_B\to\mathcal L\). On \(S\) the chosen variations give a commutative diagram of exact rows
\[
 \begin{array}{ccccccccc}
  0&\to&K&\to&P\otimes\mathcal O_S&\to&(\mathcal L|_S)^{12}&\to&0\\
   &&\downarrow&&\downarrow&&\Vert\\
  0&\to&N&\to&N_{S/B}&\to&(\mathcal L|_S)^{12}&\to&0 .
 \end{array}
\]
Use the sign of the normal displacement for the evaluation in the top row. The equation directions give the surjection on the right. The middle arrow is onto because the simultaneous translations span the ambient tangent space at every point. Hence \(K\to N\) is onto, and
\[
          0\to (M_{\mathcal L}|_S)^{12}\to K\to\mathcal O_S^{16}\to0.  \tag{2}
\]
The translation parameters here do not require a hypothesis about the Hilbert scheme over varying lines. They were added with their own given lifts.

## The elliptic factors

Write \(\mathcal L=\boxtimes_i L_i\) with each \(L_i\) of degree \(t\) on its elliptic curve. The kernel \(M_{\mathcal L}\) is a quotient of a sum of copies of the pulled-back \(M_{L_i}\). Indeed the kernel of the tensor product of surjective evaluation maps is the sum of the kernels from the individual places, with all other section factors left free.

After a finite etale cover, each \(M_{L_i}\) splits into lines of numerical class \(-aD_i\) in pulled-back units. Here are the details. Its dual is generated, has rank \(t-1\), degree \(t\), and has no trivial quotient because \(H^0(M_{L_i})=0\). A proper nonzero quotient bundle of rank \(r<t-1\) is also generated and has no trivial quotient. A nonzero map to the trivial line would be surjective by generation. Hence its first cohomology is zero by elliptic duality. Generation requires at least \(r+1\) sections, since \(r\) would trivialize it. Riemann-Roch gives slope at least \((r+1)/r>t/(t-1)\). This proves stability.

Pull back by multiplication by \(t-1\). Semistability persists, since a destabilizing first slope subbundle would be invariant under the deck group and descend. The new slope is an integer. A semistable bundle of degree zero on an elliptic curve contains a degree-zero line. Twist by a point, obtaining as many sections as the rank. At some point evaluation has a kernel, by the positive degree of the determinant or by generic rank failure. The corresponding section vanishes at a point, giving a subline of degree at least one and hence exactly one before untwisting. Apply this after making the pulled-back slope zero by a line twist. The sum of all sublines of the original pulled-back slope is a direct sum of some of them. Indeed adjoining a line outside a previously spanned generic subspace gives a generically direct sum, already saturated by semistability. This sum is nonzero and deck invariant before the auxiliary line twist. It must be the entire bundle by stability downstairs. This proves the splitting claim.

Pull back the surface by this product cover and work on one component, which still covers the original surface. We use the same letters for all pulled-back classes. Every intersection number scales by the covering degree, so the ratios and coordinate identities are unchanged. The map to \(N\) from the left in (2) is induced by maps from lines with classes \(-aD_i\). Moreover on \(\pi:\mathbb P(N)\to S\) of one-dimensional quotients, with tautological class \(\zeta\), the divisor \(\zeta+aH\) is nef. On a curve, a quotient line of the pulled-back \(K\) receives a nonzero map either from one of these lines or from the trivial quotient in (2). Its degree plus \(aH\) is nonnegative since \(H-D_i\) is nef. Vertical curves satisfy the test too. The determinant \(\gamma+2aH\), where \(\gamma=c_1(N)\), is likewise nef, by taking the two quotient ranks on a curve or by intersecting \((\zeta+aH)^2\) over the curve.

## The three possible ranks

Divide the intersection form on \(S\) by \(H^2\) for the calculations, so \(H^2=1,\ H D_i=1/16,\ D_i^2=0\). For a divisor \(D\) write \(D_\perp=D-(DH)H\). The form on perpendicular classes is negative definite by Hodge index. In particular
\[
   \gamma^2+a\gamma D\ \le\
    \delta^2+a\delta(HD)+\frac{a^2}{4}\big((HD)^2-D^2\big)             \tag{3}
\]
by completing the square. Consider the generic rank of the image of the left term of (2) in \(N\).

**Rank zero.** Then \(N\) is generated by the trivial quotient, \(\delta\ge0\) and \(c_2(N)\le\gamma^2\le\delta^2\). The first inequality follows from nefness of \(\zeta\) by integrating its cube.

**Rank one.** Saturate the image. It is a line of class \(\ell=\Gamma-aD_i\) for an effective divisor \(\Gamma\), since it receives a nonzero map from one of the given lines. The torsion-free quotient is \(I_F(G)\) for a finite subscheme \(F\) and a line of class \(G=\gamma-\ell\). This quotient is generated by the trivial part of (2). Thus \(G\) is nef and the normalized length of \(F\) is at most \(G^2\) by intersecting two general generating sections, with the trivial case immediate. Hence
\[
   H\Gamma\le\delta+a/16,\qquad
   R\le\ell G+G^2=\gamma G
        \le\gamma^2+a\gamma D_i+2a H\Gamma .
\]
We used nefness of \(\gamma+2aH\) for the last step. Formula (3) now gives
\[
   R\le\delta^2+\tfrac{33}{16}a\delta+\tfrac{129}{1024}a^2 .
\]
This is below the right side of (1) for \(\delta\ge-a/16\). For numerically trivial \(\gamma\) the earlier bound \(R\le\gamma G\) is zero.

**Rank two.** Take two generically independent maps from the lines, of classes \(-aD_i,-aD_j\). The indices may coincide. Saturate only the first, giving a line of class \(\Gamma-aD_i\) with \(\Gamma\) effective. The determinant of the two maps after this saturation gives
\[
                         H\Gamma\le \delta+a/8 .
\]
Their divisors on \(\mathbb P(N)\) have classes \(\zeta+aD_i-\Gamma,\ \zeta+aD_j\). They have no common component. The first has no vertical component because its defining section vanishes on the base only in codimension at least two. The horizontal parts differ at the generic point by independence. Therefore
\[
      (\zeta+aD_i-\Gamma)(\zeta+aD_j)(\zeta+aH)\ge0 .
\]
Use \(\pi_*\zeta=1,\ \pi_*\zeta^2=\gamma,\ \pi_*\zeta^3=\gamma^2-c_2(N)\). With \(D=D_i+D_j\) this gives
\[
 R\le \gamma^2+a\gamma(D+H)+a^2(D_iD_j+1/8)
                                    -(\gamma+aD_j+aH)\Gamma .
\]
The last term is at most \(a H\Gamma\) by the nefness proved above. Apply (3) with \(H D=1/8,\ D^2=2D_iD_j\). This yields
\[
      R\le\delta^2+\tfrac{17}{8}a\delta
                   +a^2\big(\tfrac14+\tfrac1{256}+\tfrac12D_iD_j\big).
\]
Hodge index on \(D\) gives \(D_iD_j\le1/128\), proving (1). For numerically trivial \(\gamma\) the term with \(\Gamma\) in the preceding display before (3) is nonpositive. The upper bound then reduces to \(a^2(1/8+1/128)\), as claimed.

[Check 138](receipts/138_normal.json) tests the completed squares on 2,400 rational data sets, the elliptic slope inequalities, and the comparison at six cut degrees. At \(t=5\) the bound in (1) at zero is \(825/2048\), which does not suffice for the contradiction. At \(t=6\) replacing \(1/200\) by \(1/180\) would exceed what the calculation gives.
