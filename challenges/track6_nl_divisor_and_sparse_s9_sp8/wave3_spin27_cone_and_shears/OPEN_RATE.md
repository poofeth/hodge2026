# The fourth-power period estimate off an arbitrary curve

Use the fourfold family of [the open return](OPEN_RETURN.md), one length \(h\) jet on the generic line in the algebraic coordinates of [the period chart](SPIN_CHART.md) and a rank \(r\) bundle \(W_h\) on an open with omitted set of codimension at least three. Write \(F=j_*W_1\), and suppose
\[
          c_1(F)=0,\qquad \operatorname{ch}_2(F)
             =\alpha Z|_X+\beta\theta^2|_X,\quad \alpha\ne0 .
\]
Fix \(r,\alpha,\beta\) and the fourfold family. With \(M\) the maximal slope of \(F\) in the fixed very ample units, there is a constant \(C\) independent of the open, bundle and order such that
\[
             \boxed{\quad \log h>C(1+M)^4
                 \quad\Longrightarrow\quad
                      \text{the ordinary class criterion}.\quad}      \tag{1}
\]
Thus if the criterion fails, every rank-two lift as in [the presentation](OPEN_TWO.md), including arbitrary other bundles with the indicated central classes off arbitrary curves, satisfies \(M\ge(\log h/C)^{1/4}-1\). The implication is conditional. The positive row obstruction for the particular presentation is unconditional.

## Restoring the ambient two-form class

Apply [the finite extension argument](FINITE_IMAGE.md), giving a flat perfect sheaf \(B\) outside a finite set at some length
\[
                           h'\ge h/(1+C_0(1+M)^4).
\]
We will use a surface contained in the original open. A general intersection of two divisors of the chosen fixed sufficiently very ample degree misses the omitted curves and points on the central fourfold. Lift the two equations to length \(h'\). Their normal neighborhoods of **every** thickness lie in the open since their underlying closed sets do.

First one can make the determinant of the bundle trivial by a line twist. The determinant of \(F\) has an \(r\)-th root on the center by divisibility of \(\operatorname{Pic}^0\). Indeed the first Chern class vanishes also integrally by weak Lefschetz and torsion freeness, and \(\operatorname{Pic}^0(X)\) comes from the abelian variety. Lift the root by the smooth dual abelian scheme. The remaining line on the open reduces to the trivial line. It has an \(r\)-th root there by the logarithm of nilpotent units in characteristic zero. In more detail its class is in the image of first cohomology of \(1+x\mathcal O\), where taking \(r\)-th powers is an isomorphism. Equivalently do this for \(\det B\) outside the finite set. Its central determinant is the restriction of \(\det F\) by extension of the line identification from the original open. The twist does not change the central second character or the slopes. We may use the twisted perfect complex throughout.

The half trace of the Atiyah square of \(B\), with relative forms over the jet ring, belongs to \(H^2(\Omega^2)\) outside a finite set and agrees with the bundle class on the open. This operation on perfect complexes is also obtained by additivity on a finite vector bundle resolution. The open in question is quasi-projective over the Artin ring. At the omitted points the local rings are Cohen-Macaulay of dimension four and the relative forms are locally free. By local cohomology, restriction from the full fourfold jet to this complement is an **isomorphism** in \(H^2(\Omega^2)\). Thus the required ambient class exists. On the central fiber it has the stipulated value by injectivity of restriction to the original open, where only codimension three is known. The difference between injectivity in codimension three and surjectivity in codimension four explains the need for the finite extension step.

## The order remaining

On a very general choice of the testing surface the maximal slope is bounded by \(C_1(1+M)\), by the two restriction steps in [the defect estimate](FINITE_IMAGE.md). The ambient class condition of [the linear thickness argument](LINEAR_COST.md) has just been verified. Take the required normal thickness there. The period test on this surface gives the ordinary class when
\[
           \log h'> C_2(1+M)^4 .
\]
All size estimates are uniform for the auxiliary cuts because their degrees are fixed. Since
\[
             \log h'\ge\log h-\log(1+C_0(1+M)^4),
\]
(1) follows. If the initial generic line is in the original period coordinates, use the independent line in the algebraic coordinates of [the period chart](SPIN_CHART.md) instead when starting with full point jets. For the rate on a single line, use the latter coordinates in the hypotheses. The map from the completed local ring is still injective. The qualitative [open return](OPEN_RETURN.md) works with either choice of coordinates.

In particular an actual chain of local equations with a rank-two bundle on the open through just one sufficiently high order relative to its slope would already imply [bounded rank-five representatives](WHOLE_TOWER.md) with the fixed multiplier on the whole branch unions. Compatibility of those local equations as \(h\) varies is unnecessary.

[Check 263](receipts/263_open_rate.json) tests the depth threshold, the two restrictions, the order retained and the logarithmic loss.
