# Two equations through many general pairs

Let \(Y\) be a smooth irreducible projective variety of dimension
\(d\ge4\) with very ample \(H\). Write \(h=\int_Y H^d\). Take finitely
many positive integers \(a_i\), and general pairs of divisors of
\(a_iH\), one pair per index. Write \(T_i\) for their intersections.
Put \(Q=\sum_i a_i^2>0\).

There are two sections of \(rH\), each vanishing on all \(T_i\), with
no common divisor on \(Y\), where
\[
      R=d\lceil\sqrt{hQ}\rceil,\qquad
      r=(1+32h(d-1))hR .                                              \tag{1}
\]
In particular the bound grows as \(\sqrt Q\), independently of the
number of pairs. General means on a nonempty Zariski open set for
each fixed list. The constant is chosen for a short uniform proof.

## A lower bound on each sublist

For every nonempty sublist \(J\), a nonzero section of \(sH\)
vanishing on its complete intersections must satisfy
\[
                            s>\sqrt{Q_J}/4,\qquad
                 Q_J=\sum_{i\in J}a_i^2 .                             \tag{2}
\]
It suffices to give an example for each sublist. On the parameter
space where each pair is a regular sequence the intersections are
flat separately. The condition that a section vanish on the whole
family member is closed. Indeed the open where the section is nonzero
on points has open image under a flat finitely presented morphism,
for reduced fibers. For arbitrary fibers one can instead restrict the
universal section to each family and twist both source and target by
a common high power. The induced map on sections is a map of vector
bundles by higher vanishing and base change, and its vanishing is
equivalent to that of the section by generation. Project away the
projective space of candidate sections. Finally intersect the finitely
many dense opens.

Round each \(a_i\) down to a power of two \(u_i\). Let \(m\) be the
largest power of two with \(m^2\le\sum_{i\in J}u_i^2\). Then
\(m>\sqrt{Q_J}/4\) and all \(u_i\le m\). Tile an \(m\)-by-\(m\)
square by some of the squares of sides \(u_i\). To do this, take the
available squares in decreasing size, fitting as many as needed into
the vacant squares at each scale, subdividing the rest into four
before going to the next scale. The area condition makes the process
finish with no vacancy.

Take \(m\) general divisors of \(H\) for the rows and \(m\) others
for the columns. For a tile use the product of its row sections and
the product of its column sections, adding general remaining factors
to reach \(a_i\) in both. Thus the union contains every cell of the
grid. The grid is the reduced complete intersection of the two
products of degree \(m\), by transversality and purity. A section
of degree \(s<m\) vanishing on it is zero by Koszul. The two
\(H^0\) groups at degree \(s-m\) and \(H^1\) at degree \(s-2m\)
vanish by negativity and duality with Kodaira vanishing. This proves
(2).

In particular if an integral divisor \(D\) of degree
\(\beta=D H^{d-1}\) contains the members of \(J\), then
\(Q_J<16\beta^2\). Indeed a general finite linear projection of \(Y\)
to \(\mathbb P^d\) takes \(D\) to a hypersurface of degree at most
\(\beta\), by the projection formula. Pull back its equation.

## Finding the first section

Use the elementary bounds
\[
  h^0(Y,sH)\ge {s+d\choose d},\qquad
  h^0(T_i,sH)\le h a_i^2 {s+d-2\choose d-2} \quad(s\ge0).
\]
The first follows from finite projection. The second follows by
cutting successively with general hyperplanes until reaching
\(h a_i^2\) points. At each step use the restriction sequence,
starting with no sections of negative degree on the positive
dimensional reduced intersections. Since
\((R+d)(R+d-1)>hQ d(d-1)\), there is a nonzero section \(F\)
of \(RH\) vanishing on all members.

## Avoiding each divisor of the first section

Fix a reduced irreducible divisor \(D\) of \(F\) of degree \(\beta\le hR\).
Let \(J\) be the list of all \(T_i\) lying in \(D\). The image on
\(D\) of the sections of \(sH\) has dimension at least
\[
                   \beta {s-\beta+d\choose d-1}
                         \quad (s\ge\beta-1).
\]
It suffices to use polynomial sections in the embedding. Successive
general hyperplane cuts give this time a **lower** bound. The new
polynomial restrictions are quotients and the preceding degree
injects into the kernel by multiplication by the cutting form.
After \(d-1\) cuts the \(\beta\) distinct points impose \(\beta\)
conditions in degrees at least \(\beta-1\) by products of separating
linear forms. Successive summation gives the bound.

Set \(s=32h(d-1)\beta\). We have
\[
 \beta {s-\beta+d\choose d-1}\ge
 \frac{\beta}{2}{s+d-1\choose d-1}
   > 16h\beta^2 {s+d-2\choose d-2}.
\]
For the first inequality the quotient of the binomials is at least
\((1-(\beta-1)/(s+1))^{d-1}\). By (2) and the upper bound on the
members this gives a section vanishing on \(J\) but not identically
on \(D\). This also works if \(J\) is empty.

The remaining members are contained in the union of the other
divisors of \(F\) by irreducibility. That reduced union is contained
in a polar divisor of degree in units of \(H\) at most \(hR\) missing
a specified point of \(D\) off the union. Indeed use the same projection
argument with a general projection separating that point from the
union. In the embedding, the fiber plane through the point can avoid
a closed set of dimension \(d-1\), by the dimension count. Take the
product of the equations of the projected components. For an empty
union use the unit.

Multiply the two sections and pad to (1) by sections not vanishing
identically on \(D\). This rules out \(D\) as a fixed divisor of
the system in that degree. Since there are finitely many components,
a general member avoids them all. To get two sections in the same
degree without introducing a common divisor, note that the system
also contains \(F\) times the generated system of degree \(r-R\).
It therefore has no fixed divisor at all. Two general members
have the desired property.

[Check 219](receipts/219_two_equations.json) tests the packing,
the section inequalities and a case in which a special list loses
the lower bound (2).

## A special transverse list with a fixed divisor

There is a genuine exception to using generality. For \(d=4,16\)
put \(m=d/2\). Choose two general sections of
\(H\boxtimes\mathcal O_{\mathbb P^1}(m)\) on \(Y\times\mathbb P^1\)
and let \(\Gamma\) be their common zero scheme. It is smooth and
irreducible by Bertini and ampleness. Projection to \(Y\) is finite
since the \(2(m+1)>d\) coefficient sections have no common zero.
Its image is an integral divisor. For a prescribed list of \(N\)
distinct points of the line the fibers are smooth complete intersections
of two divisors of \(H\), with all simultaneous intersections transverse.
For any at most \(m+1\) parameter values the evaluations are independent
by polynomial interpolation. An intersection of \(m+1\) fibers is empty.

Every ambient section of \(sH\) vanishing on this list contains the
whole image divisor if \(N>2ms\). Otherwise its restriction to
\(\Gamma\) cuts an effective divisor containing the \(N\) distinct
fibers. Intersecting with \(H^{d-2}\) gives \(2msh\ge Nh\), by the
complete intersection formula on the product. The image itself lies
on a polar divisor of fixed degree, for instance by the projection
argument above. Here no bound proportional to \(\sqrt N\) works
for two equations without a common divisor.
