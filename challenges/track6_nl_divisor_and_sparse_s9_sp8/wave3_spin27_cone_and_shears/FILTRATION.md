# Comparing a monad with the bundle recovered from five sections

Consider the fixed central fourfold in [the joined family](TOWER.md), with \(H=\Theta^e,\ e>12t\). There is an intrinsic way to detect an apparent repair by the terms of a monad. It also works with several elementary modifications. In the following statement the twist decreases from subobject to quotient. A level may itself be a complex.

## The comparison

Suppose a perfect complex has two finite filtrations by triangles, indexed by the same ordered set, inserting zero pieces when needed. Call the two lists of pieces \(U_i,V_i\), with higher pieces first. For a higher index \(i\) and lower index \(j\), suppose
\[
             \operatorname{Ext}^{-1}(W_i,W'_j)
               =\operatorname{Ext}^0(W_i,W'_j)=0                       \tag{1}
\]
for any choice from either list at each index. Here higher means earlier in the filtration. Then the pieces at each common level are isomorphic in the derived category.

Indeed the same vanishings hold from a top part to the corresponding lower part by the long exact sequences. A map of the whole objects induces a unique map of the top parts by factoring through the inclusion in the target triangle. For an isomorphism apply this also to its inverse. Uniqueness makes the induced maps inverse. Complete the comparison to a map of triangles to get isomorphic lower parts. Repeat. This proves the assertion even when the individual cones have nontrivial maps of negative degree.

For example a bundle occurring in cochain degree \(i\) maps to one in degree \(j\) by ordinary Ext of degree \(s+i-j\) when computing \(\operatorname{Ext}^s\) between the shifted objects. Thus for two monads in degrees \(-1,0,1\), ordinary vanishings in degrees \(0,1,2\) suffice. On this fourfold for two distinct powers of \(H\) tensored by flat lines **all** the higher-to-lower groups in degrees zero through three vanish by Kodaira vanishing and duality. This includes consecutive exponents. The same holds for successive extensions of such lines at each level. Between arbitrary blocks one can use Serre vanishing and duality after sufficiently large separation. For varying blocks this condition concerns the blocks themselves. No uniform bound for unknown \(D_+,D_-\) has been assumed.

In particular, suppose the central monad terms admit subbundle filtrations in that order. The Hom vanishing makes the filtration a filtration of complexes. For the comparison one uses the actual product \(\beta\alpha=0\). Over the joined base require the product there, including all its nilpotents. If all higher-to-lower ordinary first Ext groups between the central terms vanish as well, the filtrations lift by [the subbundle argument](CUT_LEVELS.md). Any exact level stays exact over the base. An exact level can be deleted as a subcomplex or as a quotient complex at the appropriate end.

## Applying the comparison to several divisor modifications

Let \(r_0<r_1<\cdots<r_m=u\) be positive integers. Suppose the rank-four bundle \(F\) at the center has a filtration
\[
   F_0\subset F_1\subset\cdots\subset F_m=F,\qquad
   F_j/F_{j-1}=i_{j*}(Q_j|_{Y_j}),\qquad Q_j=H^{-r_{j-1}}P_j,           \tag{2}
\]
where each \(F_j\) is locally free, \(Y_j\) is an effective Cartier divisor of class \((r_j-r_{j-1})H\), and \(P_j\) is flat. Define \(L_j=Q_j(-Y_j)\) for \(j\ge1\). Assume \(\operatorname{ch}(F)=5+bZ|_X-\exp(-uH)\). Thus the corresponding character of \(F_0\) uses \(r_0\) in place of \(u\). Suppose a fixed twist of \(F_0\) has five sections spanning off codimension two and \(r_0\) is sufficiently large. By [the five-section result](FIVE_SECTIONS.md) there is an exact sequence
\[
                    0\to L_0\to W\to F_0\to0 ,
\]
where \(L_0\) has the form \(H^{-r_0}P\) with \(P\) flat. The rank-five \(W\)'s are bounded, with character \(5+bZ|_X\).

The following list is then forced in **every** monad satisfying (1) relative to this list. Use level zero for the entire middle collection of terms under comparison, without separating any internal twists of that collection.

| Level | Derived object |
| --- | --- |
| Zero | \(W\) in degree zero |
| \(-r_i,\ 0\le i<m\) | \(L_i[1]\to N_i\to Q_{i+1}\xrightarrow{\kappa_i} L_i[2]\) |
| \(-u\) | \(L_m[1]\) |
| All other separated levels | Zero |

To get this list, write \(W\to F_0\to L_0[1]\), then append the successive quotients in (2). The quotient in step \(j\) has a triangle with first term \(Q_j\) and last term \(L_j[1]\) by its line resolution. Refine the filtration and group adjacent terms with equal twist. The needed refinement follows by taking the fiber of the map to the last term of a refined quotient triangle, or directly by the octahedral axiom. This gives precisely the displayed triangles. Apply (1). When \(m=0\), the only negative piece needed is the last line in degree \(-1\).

If the levels are bundles or successive extensions of flat lines at a common twist, their comparison with each other needs no further separation. For comparison with \(W\), one fixed gap suffices since \(W\) is bounded and the flat twists form a bounded family. Other arbitrary blocks still need their own test. When the monad filtrations lift as above, the level-zero complex on its own over \(S_h\) is a monad for a rank-five bundle specializing to \(W\), by local splitting on the center and properness. The assertion about its exact integral class needs [the correction argument](MULTIPLE.md).

For individual flat lines at the negative levels, the test is especially simple. Maps within the level between nonisomorphic lines vanish and all maps of one type are constant matrices. Cancel identity pairs. At \(-u\) there must remain one line in the source. At \(-r_i\) there must remain exactly one source and one middle line and zero target. In this case \(\kappa_i=0\). A nonzero \(\kappa_i\) excludes even such a zero-signed-rank level. When the original monad has only a single middle collection and separated levels, all levels higher than this collection must be exact. Those can be removed over the base, even if the maps of their middle terms to their targets were all nonzero.

## Cost of a nonsplit middle piece

The only possibly nonzero class \(\kappa_i\) occurs for \(L_i=Q_{i+1}\) up to isomorphism. Indeed a nontrivial flat line on the product has zero cohomology by the elliptic factors. The restriction Koszul resolution and negative twist vanishings give the same through degree three on \(X\). When the lines agree, remove their common factor. The class belongs to
\[
                H^2(\mathcal O_X)=\bigwedge^2 H^1(\mathcal O_X),
                      \qquad h^1(\mathcal O_X)=16 .
\]
This identification, including products, follows by the same resolution. If the alternating rank is \(2d\), the least intermediate rank among two-extensions by bundles filtered by flat lines equals \(d\). Here the intermediate bundle means the image \(J\) of the middle map of the exact sequence
\[
                 0\to\mathcal O\to E\to G\to\mathcal O\to0.
\]

For the lower bound it suffices to assume that \(J\) is filtered by flat lines. Split it into groups with the same flat type. This is possible by induction using the vanishing of first Ext between different types and its persistence under extensions. Only the group with trivial flat type contributes to \(H^1(J)\) and \(H^1(J^\vee)\). This group comes from a successive extension of trivial lines on the product. Indeed for every such bundle on the product restriction on cohomology is an isomorphism through degree three, again by the negative twists and filtration. In particular every next extension class lifts.

On the torus such a bundle can be described in a smooth frame with Dolbeault operator \(\bar\partial+\sum N_i\eta_i\), with constant strictly upper triangular matrices and invariant \((0,1)\)-forms. To see this, invariant forms with this differential compute cohomology. Filter them by the triangular flag and use the isomorphism for trivial lines from harmonic forms. Thus one can add the next extension column by a closed invariant form, proving the description by induction. This works also for the dual. Consequently the two first Ext classes through \(J\) have representatives with invariant entries. Contracting them gives a sum of at most \(\operatorname{rk}J\) decomposable wedges. Its rank is at most twice that number. Conversely write the alternating form of rank \(2d\) as the sum of \(d\) simple wedges and take the two extensions through \(\mathcal O^d\) with those rows and columns. Their splice represents the desired class. This proves the minimum. In particular a piece of full alternating rank 16 needs 18 terms counted with rank in this two-term model. This minimum concerns the piece, without asserting that a given gluing of the other levels exists.

[Check 155](receipts/155_filtration.json) enumerates 1,232 small monad rank profiles, including 105 zero-signed-rank profiles with nonzero cohomology. It verifies the degree ranges, the alternating ranks up to sixteen and the signed integral coefficients of modification chains. It tests both a changed twist and a collapsed wedge.
