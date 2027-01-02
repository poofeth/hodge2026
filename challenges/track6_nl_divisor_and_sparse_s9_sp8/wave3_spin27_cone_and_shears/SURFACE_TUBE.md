# A bundle near one surface suffices

There is a second surface criterion, involving **bundles** rather than
surface cycles. Here the surface can be fixed in advance. Nothing has
to be constructed away from its infinitesimal neighborhoods.

Let \(\mathcal Y\) over \(A=\mathbb C[[t_0,\ldots,t_6]]\) be either the
fourfold family \(\mathcal X_A\) of [the tower](TOWER.md) or the full
sixteenfold family \(\mathcal B_A\). Write \(Y\) for its center, \(d=\dim Y\),
\(p=d-2\). Take a relative very ample power \(H\) of the polarization.
Cut by \(p\) sections of one sufficiently high fixed power \(L=H^v\)
to give a smooth relative surface \(\mathcal S\), with center \(S\).
Write
\[
       J=\mathcal I_{\mathcal S}+\mathfrak m\mathcal O_{\mathcal Y},
       \qquad N_n=(\mathcal Y,\mathcal O_{\mathcal Y}/J^n)
\]
with the evident closed subscheme convention. Then \(N_1=S\).
The orders may also be taken separately in the two ideals, provided
both go to infinity.

The following condition is equivalent to [the ordinary class criterion](GAUSSIAN_PROJECTOR.md).

* On arbitrarily high \(N_n\) there are vector bundles of one fixed rank,
  of first class zero on \(S\), with bounded maximal slope **on \(S\)**
  and the following value on the first central normal neighborhood:
  \[
           \eta_2=a\,Z|_Y+c\,\theta^2|_Y
                  \quad\text{in }H^2(S,\Omega_Y^2|_S),\qquad a\ne0.     \tag{1}
  \]
  The notation on the right means restriction **keeping the ambient
  differential forms**, and \(a,c\) are fixed rational numbers.

In the forward construction from the ordinary criterion rank five on
the fourfold or 17 on the sixteenfold and \(c=0\) suffice. In the return
direction any fixed rank works. In particular one may allow arbitrary
failures of local freeness off the one surface and arbitrary higher
Chern classes. The hypothesis on the first class may also be replaced
by a fixed first class, since it is only used for the surface polynomial.

## Reading the primitive coefficient

Let \(S[2]\) be the subscheme on the central \(Y\) defined by
\(\mathcal I_{S/Y}^2\). For a bundle on \(N_2\) restrict it to \(S[2]\).
Use the Atiyah class there, restricted to \(S\), with values in
\(\Omega^1_{S[2]}|_S=\Omega^1_Y|_S\). The equality follows by differentiating
the squared ideal. Equivalently use the first derivatives of the transition
functions on \(S\) in all \(Y\) directions. Put \(\eta_2\) equal to half
the trace of the cup square with wedge on the forms, using the same
algebraic Chern normalization on both sides of (1). These are ordinary
vector bundle cocycles. For a bundle coming from \(Y\) this computes
the restricted second Chern character. The same holds for a perfect
class represented by a bundle in a neighborhood of \(S\), by additivity
on a locally free resolution there.

The map
\[
          H^2(Y,\Omega_Y^2)\longrightarrow H^2(S,\Omega_Y^2|_S)
\]
is injective for the indicated choice of \(v\). In the Koszul resolution
of the ideal tensored by \(\Omega_Y^2\), the groups to kill are
\(H^{i+1}(Y,\Omega_Y^2\otimes L^{-i})\), \(1\le i\le p\).
Every exponent \(i+1\) is strictly less than \(d\). Use duality and
Serre vanishing for large \(v\). This is where dimension two of \(S\)
matters. The usual top degree on \(S\) alone would forget the primitive
class. Applying the map of forms to \(\Omega_S^2\) does give that degree
from (1). Thus Riemann-Roch fixes the whole Hilbert polynomial of the
bundle on the surface.

## From separate orders to one formal bundle

By [the boundedness theorem used for the curve test](CURVE.md), the
central bundles on the smooth projective surface are bounded. The same
holds on each **fixed** \(N_k\) for restrictions from all higher orders.
Indeed the conormal layers on \(S\) are
\[
              J^i/J^{i+1}=\operatorname{Sym}^i
                   (\mathcal O_S^{\,7}\oplus (L^{-1}|_S)^p).
\]
The seven parameters and the \(p\) defining equations are a regular
sequence locally, and the given equations trivialize the indicated
summands after twisting. For \(k\) fixed, twist by a sufficiently high
power of \(H\) to give generation and higher vanishing on every bundle
on \(S\) tensored with each of these first \(k\) layers. The filtration
of the bundle on \(N_k\) gives the vanishing and the lifting of sections
generating on \(S\), which then generate by Nakayama. This gives a single
Quot scheme of finite type for that \(k\), with a locally free open set.

Impose isomorphisms of successive restrictions. These are finite type
conditions with auxiliary variables. For instance one can twist both
bundles to obtain generated bundles with higher vanishing and then
specify inverse maps on sections carrying the two evaluation kernels
into one another. On affine parameter charts use finite presentations
of the kernels by twists and the induced equations on sections after
a further common twist. This describes the isomorphism schemes by
finitely many equations on each chart. Condition (1) is algebraic on
the second chart. On an affine base of parameters use the relative
Atiyah cocycle along \(S[2]\), then push its square into
\(H^2(S,\Omega_Y^2|_S)\) tensored by the coordinate ring, by flat base
change over the field. For the first class use the components of the
central family.

One may now pass to a compatible sequence. Use finitely many affine
charts at each fixed step and pass to an infinite subsequence for each
successive finite prefix, or take their finite disjoint union before
imposing the equations. Each finite part of the resulting countable
system is solvable by restriction from a sufficiently high order.
The [countable field argument](SIGNED_SURFACE.md) gives a solution to
the whole system, including the restriction isomorphisms.

Fix a normal thickness \(j\) along \(\mathcal S\). The compatible solution
restricts to all base orders on \(\mathcal S[j]\) defined by
\(\mathcal I_{\mathcal S}^j\), since the two filtrations are cofinal.
By [Grothendieck existence](https://stacks.math.columbia.edu/tag/087V)
on this projective scheme over \(A\), these bundles give a bundle there.
Local freeness follows at the central points by completion and hence
everywhere by properness. Full faithfulness keeps the restriction
isomorphisms as \(j\) varies. We now have a formal vector bundle along
the **whole relative surface**.

## Algebraizing by the pencil of cuts

Let \(\pi:\widetilde{\mathcal Y}\to\mathcal Y\) be the blowup along
\(\mathcal S\), with exceptional divisor \(E\). The defining sections
give a projective morphism
\[
              q:\widetilde{\mathcal Y}\longrightarrow
                               \mathbb P^{p-1}_A .
\]
The divisor \(E\) is relatively ample for \(q\). In fact
\(\mathcal O(E)=\pi^*L\otimes q^*\mathcal O(-1)\), and the graph is closed
in \(\mathcal Y\times_A\mathbb P^{p-1}_A\).
Here \(E=\mathcal S\times_A\mathbb P^{p-1}_A\).
In particular along \(E\) the map is smooth of relative dimension
three, with \(E\) a relative Cartier divisor. Locally the regular
parameters of the normal directions are replaced on a blowup chart
by one of them and the \(p-1\) ratios. This also proves the required
regularity on every fiber along \(E\), without any smoothness assertion
for the other points of the pencil members.

Pull the formal bundle back to the completion along \(E\).
Apply [Grothendieck, SGA 2, Expose XII, Theorem 3.1](https://arxiv.org/pdf/math/0511279#page=125)
([statement in English](https://grothendiecksga.com/read/sga2/en/XII-3.html)).
The base of \(q\) is noetherian with an ample line. The formal bundle
is flat over that base by smoothness along \(E\) and flatness of
completion. The defining section is regular on the fiber bundles and
the restriction to each divisor fiber has depth two at closed points,
since those fibers are smooth surfaces. The theorem gives a coherent
sheaf \(G\) on the blowup, agreeing with the formal bundle and locally
free near \(E\).

The ordinary complex \(R\pi_*G\) is perfect on the regular \(\mathcal Y\).
Its completion along \(\mathcal S\) is the prescribed formal bundle in
degree zero. For detail, on \(jE\) the sheaf is the pullback of the
given bundle on \(\mathcal S[j]\), and
\[
                 R\pi_*\mathcal O_{jE}=\mathcal O_{\mathcal S[j]}.
\]
For \(j=1\) this is the projective bundle computation. On incrementing
\(j\) use the layers \(\mathcal O_E(-jE)\), with projective fiber twist
\(\mathcal O(j)\). Their pushes are exactly
\(\operatorname{Sym}^j(\mathcal I_{\mathcal S}/\mathcal I_{\mathcal S}^2)\)
with no higher pushes, by the natural map from the corresponding ideal
powers. The assertion follows by projection formula and the theorem on
formal functions. Thus \(R\pi_*G\) is a bundle near \(S\), and its
central restriction gives (1). By injectivity above, its central
second character on \(Y\) has the stated nonzero primitive part.
[The Gaussian projection](GAUSSIAN_PROJECTOR.md) proves the result.

[Check 205](receipts/205_surface_tube.json) tests the degree indices,
both filtrations, the exceptional layers and the failure on replacing
the surface by a curve or passing to its ordinary degree.
