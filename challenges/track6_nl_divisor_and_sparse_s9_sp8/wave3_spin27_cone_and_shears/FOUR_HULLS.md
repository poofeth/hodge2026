# Rank four is impossible even for a semistable reflexive sheaf

On the marked Gaussian product there is **no** slope-semistable
reflexive sheaf \(R\) of rank at most four with
\[
                 c_1(R)=0,\qquad \operatorname{ch}_2(R)=a Z,
                     \qquad a>0 .
\]
No higher character or deformation hypothesis is used.
[The earlier argument](LOW_RANK_HULLS.md) covers ranks up to
three. In rank four [local regularity](CONE.md) followed by
[the fourth-minor bound](RANK_FIVE_TEST.md) excludes stability.

## Two factors

Apply [the varying metric argument](CENTRAL_ENERGY.md) to a
slope-stable filtration. With two factors at least six directions
are active. There are no codimension-two defects. Both first
classes lie on the same possibly missing Clifford axis by
[the first-class calculation](SIX_METRICS.md). For either partition
\(3+1\) or \(2+2\) the [one-axis test](ONE_MISSING.md) puts all
centered second characters on the square of this axis as well.
Hence the sum cannot be \(a Z\). For example in the symmetric chart
the axis square uses one of 36 independent covariance coordinates
whereas \(Z\) uses all of them.

## Three or four factors

With three factors the ranks are \(2,1,1\), and at least five
directions are active. There are again no codimension-two defects.
The first forms \(x_0,x_1,x_2\) of the three hulls lie in a common
two-space of Clifford axes. Thus the corrected rank-two character is
\[
                      U=a Z-x_0^2/4-x_1^2/2-x_2^2/2 .
\]
Rotate the two missing directions into \(g_1=XJI\otimes I_2\) and
\(g_6=ZJZ\otimes I_2\) of the original chart, with indices
starting at zero. The choice of these two particular words matters.

In the [avoiding-plane proof](LOW_RANK_HULLS.md) take the plane with
indices \(0,1,8,9\) and the three-term input
\(u=e_1e_9-e_3e_{11}-e_7e_{15}\).
Both omitted matrices send the plane into spatial coordinates
\(2,6\), disjoint from the input and its quaternionic conjugate.
Hence every first-form correction restricts to zero on the plane
and on all the input-to-plane entries needed in the two pairings.
Their values for \(U/a\) are exactly \(-144,-384\) as for \(Z\).
The corrected bundle on an avoiding translate is simple by the
same rank-four matrix of the plane proof. The primitive norm would
therefore require
\[
                       -144+384/3=-16\ge0 .
\]
The singular set has codimension at least eight, and the approximation
by rational quaternionic planes in the plane proof still applies
if the initial rotation is irrational. This excludes three factors.
Four lines were already excluded by the rank-16 partial transpose in
[the metric proof](CENTRAL_ENERGY.md).

[Check 230](receipts/230_four_hulls.json) verifies the complete list
of rank partitions, the two axes, the numerical pairings and a
wrong-axis fault. The conclusion also applies to a bundle on an
open set whose complement has codimension at least three, by taking
its reflexive extension. It is a statement on the product. A
rank-four bundle on the test fourfold alone need not extend there.
