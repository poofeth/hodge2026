# The positive line persists for the actual moving-point examples

Use the [construction on normal boxes](RECTANGULAR.md), with
[general auxiliary pairs](POINT_COST.md). On the reduced surface
the central bundle has a section after twisting by \(H^{-w}\),
where
\[
           q\in\{11,23\},\qquad w=\lceil\sqrt{qR^2+C}\rceil .
\]
The zero set \(P\) consists of a fixed finite reduced set, \(q\)
complete intersections of pairs of degree \(R\), and
\(e=w^2-qR^2-C\) further complete intersections of pairs of degree
one, in units of \(H\). They are mutually disjoint. The determinant
of the bundle is trivial. For all sufficiently large \(R\), the
positive line on the reduced surface passes [the section test](SECTION_SQUARE.md).

In particular **deforming these bundles cannot lower the slope**.
This holds for arbitrary actual one-parameter deformations of their
central restrictions on the fixed polarized surface and for deformations
over the given smooth period chart. No pair has to be kept fixed in
the deformed bundle, and there is no assumption on its presentation.
In a jet of order \(h\), modulo the \(h\)-th power of the ideal,
one retains the line modulo power \(\lceil h/2\rceil\), including
on simultaneous normal and period neighborhoods. This result is
about deformations of the stated central bundles. Changing the
central bundle by an elementary modification is a separate operation.

## Separating the zero set

We need surjectivity of evaluation of \(\omega_S(2w)\) on \(P\).
All sections used to define the pairs can be chosen from the
ambient linear systems. It suffices to exhibit one configuration,
since surjectivity is open in the space of disjoint transverse
intersections of the given degrees. Choose degree \(f\) large
enough to give equations through the fixed finite set with no
other base points, and to give independence on that set for
\(\omega_S(l)\) when \(l\ge f\). Use rows and columns of general
sections on the surface. Every intersection of one row with one
column is transverse, with all of these cells disjoint, by
Bertini and avoidance of triple intersections. We can also avoid
any fixed finite set.

Arrange the \(q\) large pairs in different cells of a grid of
\(r\) rows and \(s\) columns of degree \(R\), with
\[
               (q,r,s)=(11,3,4),\quad (23,5,5).
\]
At least one cell is missing. Arrange the \(e\) smaller pairs in
a second grid of \(j=\lceil\sqrt e\rceil\) rows and columns of
degree one, with the empty grid allowed. All row products are
nonzero on the points of the other grid and the fixed set. For
large \(R\),
\[
             2w>(r+s-1)R+j+f,\qquad 2w>rR+2j+f.                     \tag{1}
\]
Indeed \(e<2w,\ j=O(\sqrt R)\), and \(2\sqrt q>r+s-1\) for both
choices.

For the fixed set, multiply by both row products and apply (1).
For the small grid multiply by the large row product and an equation
of degree \(f\) through the fixed set nonzero on the grid. The
remaining exponent is greater than \(2j\), so the whole small grid
imposes independent conditions by Koszul and Kodaira vanishing.

For the large grid use the small row product and the fixed-set
equation, leaving exponent \(d=2w-j-f>(r+s-1)R\).
The full grid \(G\) is the complete intersection of the two products
of degrees \(rR,sR\). All linear relations on evaluations of
\(\omega_S(d)\) on it are residues of sections of
\[
                         H^{(r+s)R-d}.
\]
Indeed the two intermediate first cohomology groups vanish since
\(d>rR,sR\). The cokernel of evaluation embeds in
\(H^2(\omega_S(d-(r+s)R))\) by Koszul. The dual map is given by
restriction and the complete intersection trace, as in the section
test. A relation supported on the chosen cells must vanish on one
entire missing cell. The exponent of the possible section is
strictly less than \(R\), so vanishing on that cell forces it to
be zero, again by Koszul and the negative line vanishings. Thus
the chosen large cells impose independent conditions too.

The three interpolation arguments together give the required
surjectivity. This condition and the spanning condition in
[the point construction](POINT_COST.md) are nonempty open conditions
on the same irreducible space of choices with first base lifts.
They can hold simultaneously. The square calculation therefore
applies to any choices of the extension generators for these points.

[Check 235](receipts/235_grid_sections.json) verifies the two
asymptotic margins and finite evaluation models for both sizes.
At the first excluded exponent a relation can again survive after
deleting a cell.
