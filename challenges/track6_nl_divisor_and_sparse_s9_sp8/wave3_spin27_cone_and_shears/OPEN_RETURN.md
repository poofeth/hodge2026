# A rank and slope test off a curve

It suffices to find a bounded maximal slope for bundles on an **open subset** of the fourfold. The complement may be any closed set of dimension at most one, changing with the order. The rank can be two. One need not fix a Hilbert polynomial on the fourfold, control the lengths of defects on the omitted set, or extend a prescribed K-class to the whole fourfold at the finite orders.

Use the generic straight line of [the field argument](GENERIC_RETURN.md). Write \(K=\overline{\mathbb C(u_1,\ldots,u_7)}\), \(T=K[[x]]\), and map the seven coordinates of \(A\) to \(u_i x\). Write \(Y\) for the fourfold over \(T\), \(Y_n\) for its reduction modulo \(x^n\), and \(X=Y_1\). Use the fixed polar slope. Suppose for arbitrarily large \(n\) there are

* an open \(U\subset X\) with complement of codimension at least three, and a bundle \(W_n\) of fixed rank \(r\) on the open \(U_n\subset Y_n\) above it,
* a bound, independent of \(n\), on the maximal slope of \(F=j_* W_1\), where \(j:U\to X\) and \(W_1=W_n|_U\),
* the identities \(c_1(F)=0,\ \operatorname{ch}_2(F)=aZ|_X+c\theta^2|_X\) with fixed rational \(a\ne0,c\).

Then [the ordinary class criterion](WHOLE_TOWER.md) holds. All the exact integral returns there follow after one fixed multiplier. It also suffices to give these data over joined rings or full point jets before restriction to the line. In this note cohomological equalities over the larger field use the marking in a fixed rational prime-adic cohomology theory, as in the field argument. The first two classes are determined by restriction to the open by localization on the smooth central variety.

Here is a proof including the step from arbitrary orders to a single algebraic family. This is related to [Baranovsky's Theorem 6](https://arxiv.org/pdf/0802.4338) for bundles off codimension three. His product setup does not give the varying fourfold directly. We give the argument over the one-dimensional base and include the boundedness needed when the open set varies.

## The extension sheaves at a fixed order

The sheaf \(F\) is coherent reflexive. For instance extend \(W_1\) coherently across the complement and take its double dual. Extension for reflexive sheaves across codimension two identifies this with \(j_*W_1\). The family of all these \(F\) is bounded by [Langer, Definition 4.3 and Theorem 4.4](https://annals.math.princeton.edu/wp-content/uploads/annals-v159-n1-p04.pdf#page=21). Indeed the rank and first two characters fix the top three Hilbert coefficients by Riemann-Roch. Here one needs the reflexive part of the boundedness theorem.

Moreover,
\[
                         R^1j_*W_1\simeq
              \mathcal Ext^1_X(F^\vee,\mathcal O_X).                  \tag{1}
\]
Take the derived dual of \(F^\vee\), represented locally by a complex of bundles in degrees zero and higher. Local cohomology with supports in the omitted set is zero below degree three on each term by depth. The localization triangle therefore compares it isomorphically through degree one with \(Rj_*W_1\). This proves (1) independently of the choice of the omitted set. In particular the right side ranges in a bounded collection. To see this, take finite locally free resolutions of the bounded central family on smooth parameter strata and stratify to make duals, cohomology and base change commute. This uses generic flatness on the images and cokernels in the resolutions followed by induction on the closed complement.

For \(1\le l\le n\) let \(E_l=j_{l*} W_l\), where \(W_l\) is the reduction of \(W_n\). For **every fixed** \(l\), the \(E_l\) range over a bounded family of coherent sheaves on \(Y_l\). Induct using the exact rows
\[
              0\to F\longrightarrow E_l\longrightarrow E_{l-1}
                              \longrightarrow R^1j_*W_1 .            \tag{2}
\]
Here all smaller levels are understood as sheaves on the larger one. The kernel of a varying map between bounded sheaves ranges over a bounded family. Extensions of two bounded coherent families are bounded as well. For detail, on flat finite type strata choose presentations by sums of negative ample powers. The Hom spaces are kernels of finite linear maps on sections, after stratifying for base change. This parametrizes the maps. For extensions, present the quotient by a sufficiently negative free sum with twists, so its first Ext into the subobject vanishes uniformly by Serre. Push out by maps from the kernel of the presentation to the subobject. This gives all extensions. Flattening the resulting families proves the boundedness claim, with no regularity assumption on \(Y_l\).

Enlarge \(U\) to the full locally free locus of \(F\). The \(E_l\) are bundles there and their maps are reductions. Indeed (1) vanishes there, so (2) is short exact. Lifting a frame in the previous level gives a map from a free module whose reduction is an isomorphism and whose restriction on the last \(x\)-power is also an isomorphism, by the given frame at order one. This follows from the multiplication maps on the original open by extension of equalities into the reflexive \(F\). Induction proves the assertion. Thus no degree bound on the original omitted sets is needed.

## One system on a common open

Use a bounded parameter family for \(E_l\) at each \(l\), and add maps \(E_{l+1}\to E_l\). Require the central sheaf to be one of the allowed \(F\)'s. These conditions are constructible on a bounded family. Reflexivity can be tested by the map to the double dual on strata as above, and the Chern classes are constant on connected flat strata on the fixed smooth variety. Require the sheaves to be bundles on the relative locally free locus of \(F\), and require each transition to induce an isomorphism there after reduction. Again these are constructible. For instance stratify for presentations, take the failure loci in the fourfold families and exclude their constructible projections. Relative Hom parameters can be introduced by the same finite presentation argument as for (2).

Every finite beginning of this countable list has a solution, by choosing a high enough actual order. There is a solution to all the conditions over \(K\). One argument uses an ultraproduct of the finite solutions over the integers, followed by field descent. The equations, inequalities, finite charts, and the chosen period family to all finite orders use only countably many field coefficients. Over the countable field they generate, the field generated by the countably many solution coordinates embeds in \(K\), since \(K\) is uncountable and algebraically closed. Equivalently use the countable polynomial compactness argument of [the degree calculation](DEGREE.md). Constructible conditions are preserved by the embedding. This gives a single \(U\) and compatible bundles \(W_l\) on \(U_l\) for all \(l\). We no longer need any particular extension chosen by these parameters.

## Stabilizing the images

Define anew \(E_l=j_{l*}W_l\), \(Q_l=R^1j_{l*}W_l\). These sheaves are coherent by (1), (2) and the same long exact sequences for \(Q_l\). For \(l\ge1\) put
\[
          I_l=\ker(Q_1\xrightarrow{x^l}Q_{l+1})
                       =\operatorname{im}(E_l\to Q_1).
\]
The arrow uses the inclusion of the last layer. The \(I_l\) increase because multiplication by \(x\) maps each order into the next, and stabilize at some \(N\) by coherence. Thus for each \(l\)
\[
               \operatorname{im}(E_{l+p}\to E_l)
                     \quad\text{is constant for }p\ge N .           \tag{3}
\]
Indeed a local lift at order \(l+p\) has obstruction in \(I_{l+p}=I_p\). Subtract a section from \(E_p\) multiplied by \(x^l\) with that same obstruction. Naturality of (2) for multiplication by \(x^l\) cancels the obstruction without changing the order \(l\) image. This proves (3) as a statement about images of sheaves.

Let \(B_l\subset E_l\) be the stable image. The transitions between \(B_l\) are surjective. The kernel of \(B_{l+p}\to B_l\) is exactly \(x^l B_p\), where \(x^l\) here denotes the inclusion from order \(p\). In fact take a representative lifted a further \(N\) levels. If it reduces to zero at level \(l\), it comes from \(E_{p+N}\) by the left exactness of pushforward for the kernel on the open. Reducing gives the assertion, and the reverse inclusion follows by the same multiplication. Thus the \(B_l\) are a compatible flat system, by the criterion for flatness over a truncated polynomial ring, and are unchanged on the open. Formal existence on the projective family gives a coherent sheaf \(B\) on \(Y\), flat over \(T\). For example the flatness follows at the closed fiber by the completed local criterion and then by properness.

Finally \(Y\) is regular, so \(B\) is perfect. Its central character through degree two agrees with \(F\) because the discrepancy is supported in codimension at least three. The marking therefore gives the indicated second character on the generic fiber over \(K((x))\). The injection \(\operatorname{Frac}(A)\hookrightarrow K((x))\), finite extension, trace and resolution argument of [the generic return](GENERIC_RETURN.md) applies also to a perfect class. One may descend a finite bundle resolution and take its alternating sum. This proves the claim.

[Check 259](receipts/259_open_return.json) tests the depth cutoff, the transition kernels and the necessity of stabilized images. [A rank-two construction](OPEN_TWO.md) proves the converse for some fixed positive coefficient and supplies the finite-order cases unconditionally without the slope bound.
