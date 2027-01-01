# Identifying one line does not join the products

For the split line products of [the packet construction](PACKETS.md), use independent generic translations of the individual factors, then one flat twist per product to identify the chosen lines. **No choice of arrows on these vertices gives an irreducible system with square zero.** This includes new matrix loops, new labels, and entirely new edge matrices. The same holds for square prescribed by scalar diagonal two-forms. The proof allows extra arrows along the same direction between different products.

This result concerns precisely the independent translations with the single alignment. Coordinated choices creating further two-step paths require another analysis.

## Two facts about steps

An edge between distinct hyperholomorphic lines has complex rank two. Its nonzero Ext requires the difference line to come from the connected quotient surface, including the flat part. Its direction \(L\) means the two-dimensional subspace of antiholomorphic forms pulled from that surface. It is a quaternionic line. Distinct directions are independent.

* A two-step path with independent directions has an injective product from the tensor of the two degree-one Ext spaces into degree two. Indeed the two surface maps together are surjective to their product. Pullback of the external product is injective by a splitting isogeny and trace. The two factors are in their lowest nonvanishing degrees, so Künneth identifies the entire tensor of arrow labels. Consequently the coefficient of **each** path through this particular middle vertex is a linear combination of coefficients of paths between the same endpoints through other vertices when the off-diagonal square vanishes. This follows by choosing a linear left inverse of the injective product. If there is no other route the coefficient vanishes.
* Write \(Z_u(\ell)\) for a loop matrix at \(u\) contracted against a linear functional \(\ell\) on the space of antiholomorphic forms. For an edge coefficient \(A:u\to v\) of direction \(L\),
\[
                  Z_v(\ell) A=A Z_u(\ell)\qquad(\ell|_L=0).         \tag{1}
\]
Indeed the sum of independent changes has complex rank four, so any other path of length two between these endpoints has to use the same surface direction twice. Its product vanishes because on that surface the nondegenerate difference has index one. Multiplication of the original edge by scalar forms factors through restriction to the kernel of the surface quotient, and on this restriction the tensor with its degree-one labels injects by Künneth. This gives (1) from the exterior sign. On a diagonal block the square says that a commutator of two loop matrices is a linear combination of the identity and returns through neighbors. The returns through a direction \(L\) disappear if either functional kills \(L\), since their forms belong to \(\Lambda^2 L\).

These facts apply before any use of balance. They concern actual coefficient matrices of the Ext classes, including arbitrary basis choices.

## Which extra arrows are possible

For each product fix one tuple as its base. Give all bases the same line type \(o\), merging its multiplicity spaces. Other vertices belong to their own products. In this proof each factor has distinct slope matrices at distinct local labels and one line type at each such label after splitting. This holds for the regular pairs used in the packets. The slope at a tuple minus its base slope is the sum of its changes in the individual factors.

Record these changes separately as a vector of matrices, extending it by zero on every other product's factors. The base vector is zero. For a generic choice of the translations, a step between two tuples requires **every nonzero entry of the difference of these vectors** to have the same surface direction as the step. To prove this, the relative flat parameter depends on the translation at a single factor through exactly the corresponding slope difference. The final common twist for that product subtracts the contribution of its chosen base. If the image of even one of these homomorphisms is not in the two-dimensional flat subtorus for the proposed step, triviality on the connected kernel fails generically. There are only finitely many tuples. Distinct tuples with the same slope have distinct flat parts generically by the same argument. This includes nonbase tuples with the slope of \(o\).

Let \(H_L\) consist of nonbase tuples for which all nonzero entries have direction \(L\). Put \(H=\{o\}\cup\bigcup H_L\). Call the other tuples interior. There are four consequences.

1. All edges between different products away from \(o\) lie in the same \(H_L\), and \(o\) has no interior neighbor.
2. Every edge in \(\{o\}\cup H_L\) has direction \(L\). There is no edge between \(H_L,H_M\) for \(L\ne M\).
3. An interior vertex \(z\) has at most one neighbor \(u\) in \(H_L\). The step to \(u\) has direction different from \(L\).
4. A two-step path \(z\to u\to o\) with \(z\) interior and \(u\in H_L\) can have other intermediate vertices only in \(H_M\) for \(M\ne L\), in the product of \(z\).

For item 3, if two such neighbors existed, subtract the two vectors of changes from \(z\). The nonzero difference would be supported entirely in \(L\). Two independent directions cannot do this unless all entries of both vectors vanish or one vector is zero. At a coordinate where both are nonzero their difference has rank four. With disjoint coordinate sets both directions would have to equal \(L\). A single common direction would itself have to be \(L\), putting \(z\) in \(H_L\). The same argument proves item 2. These arguments use the disjointness of distinct quaternionic lines, so they are unaffected by cancellation of the **sum** of several matrix entries.

## Why loops cannot bypass the two-step equations

Choose one product \(A\) with an interior vertex and call the other nonbase products \(B\). Such vertices in \(A\) exist for the packets, since even one of their two-block factors can move to a vertex at distance two with spatial rank-two change. Suppose there is a nonzero word of arrow coefficients from any interior vertex of \(A\) to any vertex of \(B\). Take a shortest such word. By projecting at vertices we can treat it as a single path. There are no loops at the ends. Any word of at most that length with a later interior vertex of \(A\) or an earlier visit to \(B\) vanishes by minimality. We will make replacements by linear combinations with that convention throughout.

First consider two consecutive nonloop steps
\[
                          u\longrightarrow o\longrightarrow w,
               \qquad u\in H_L,\quad w\in H_M,\quad L\ne M,
\]
allowing any number of loops between them at \(o\). This part kills the word. With no loops, the tensor injection replaces the path by paths through interior vertices, since there is no other common neighbor in \(H\). All those words vanish by minimality. With loops, split their functionals into ones annihilating \(L\) and ones annihilating \(M\). This is possible because the directions are independent. Reorder the loops to move each past the corresponding edge by (1). After moving them the assertion with no intervening loops applies. In the commutator errors, scalars shorten the word. A return through a vertex of \(H_P\) produces a transition between different directions at \(o\) with fewer intervening loops, since \(P\) differs from at least one of \(L,M\). This proves the assertion by induction, also when the entry or exit of the return has a different coefficient label. No exterior return at \(o\) is possible.

Now let the initial nonloop steps be \(z\to u\to v\), with \(z\) interior in \(A\). The first step must reach \(u\in H_L\) of \(A\), and \(v\) is either another vertex of \(H_L\) or \(o\). The initial step has direction \(M\ne L\). Move any loops at \(u\) past the two steps by the same splitting and reordering. The commutators use one functional annihilating \(L\), so every return through \(H\) vanishes. A return through the interior gives a shorter required path, and scalars shorten the word. Thus we can use the first two steps with no intervening loops.

If \(v\ne o\), the route through \(u\) is the only one via \(H\) by items 2 and 3. Replace it by interior routes by the tensor injection. They all vanish. If \(v=o\), take the next nonloop step out of \(o\). If its direction differs from \(L\), the preceding argument at \(o\) already applies. If it equals \(L\), replace \(z\to u\to o\) by the alternatives in item 4. Each now has an entering direction different from the exiting one at \(o\), even if loops intervene there. This proves vanishing in the last case too.

There is no such word. The invariant family generated by an interior vector in \(A\) cannot meet \(B\), contradicting irreducibility. This proves the assertion about the generic packets.

## Checks

[Verifier 71](verify_71_bridge.py) uses two independent products on three common spatial directions, repeated with different magnitudes. It keeps all 18 possible directed arrows between products, and tests the required replacements on 71 vertices, 58 of them interior. It checks the 16 independent products for two four-label surface spaces, and the two-path sign on a genuine product square. A missing route leaves a nonzero product. An added interior shortcut or an edge across different boundary directions fails the test. These finite checks illustrate the replacements. The word argument itself has no path length bound.
