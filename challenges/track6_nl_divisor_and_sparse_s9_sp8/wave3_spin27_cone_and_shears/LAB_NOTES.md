# Current checkpoint

Updated 2027-01-02 01:59 UTC. The objective is to reach \((2,-7,21,0)\) on the marked Gaussian sixteenfold or prove the exact convex bound and test the two escapes. [The report](REPORT.md) gives the second result. [The trace equality](TRACE_BOUND.md) forces the unaveraged character onto the target. [The ray](DIRECTIONS.md) and [Lagrangian](LAGRANGIAN.md) proofs explain what the two tests exclude. The strongest finite stable example has six simultaneous directions and an averaged squared projection above 99.897973399 percent. See [the integral example](INTEGRAL.md) and [the interval](receipts/45_finite.json). A seventh direction remains open.

## Current question

[The steering note](STEERING_DIRECTIVE.md) asks for bounded maximal slope, or a proof that it diverges, for representatives over arbitrarily high joined orders. The [compatible integral classes](TOWER.md) admit [rank-five bundles](INTERLEAVE.md) on one fourfold and rank 17 on the ambient family with fixed full character. Compatibility of the bundles is missing. [One curve](CURVE.md) suffices to test boundedness. A bound would give a single analytic family in all seven variables.

## Decisions and findings

* Keep the number of branches fixed. [The glued determinant](JETS.md) can already have [the full jet through degree thirteen](TOWER.md). Growing ranks with more planes do not settle the required uniform bound.
* [The explicit monad](EULER.md) has nonzero positive columns and exact product over the joined base. It retains the positive line. [The extension inequalities](CUT_LEVELS.md) remove entire high levels, including consecutive powers, with bounds depending on each nonpolar block separately.
* [The cohomology bound](COHOMOLOGY_WINDOW.md) excludes a shared twist polynomial of growing width at arbitrary input ranks. For [separate Koszul scales](TWO_SCALES.md), any bounded output forces the scales onto finitely many affine lines. At ranks through 17 with centered inputs and nonnegative minimum slopes after the first twists, [the exact slope bound](SCALE_BOUND.md) excludes every unequal ratio at large scales.
* [One divisor change](DIVISOR_TEST.md) cannot bound the interleaved examples at sufficiently large twists. [The Pfaffian method](PFAFFIAN.md) does recover a given bounded bundle from other unbounded examples. The unconditional examples have zero primitive coefficient.
* For very general cuts of degree at least six, [the surface bound](MOVING_CUTS.md) and [the conormal proof](RESOLVED_SURFACES.md) exclude a normal local complete intersection pure zero surface in the lifted Pfaffian equations. [The fourth Chern test](QUARTIC.md) excludes an everywhere rank-two plane which lifts in all seven variables.
* [Five sections](FIVE_SECTIONS.md) of a fixed twist of a rank-four quotient suffice, even if generation fails on a surface. Its ideal gives a divisor of bounded degree by [the Hilbert function estimate](SLICE_LENGTH.md) and [the incidence count](SLICE_LIFT.md). A bounded rank-five bundle then lifts, with [an integral correction](FLAT_CORRECTION.md).
* [A polar divisor](ANY_LINE.md) may have unbounded degree and any quotient line if the modified rank-four kernel has one generating twist off a curve. For the [specified negative line](SMALL_DIVISOR.md), five sections spanning off codimension two suffice. The [interleaved examples](DIVISOR_GAP.md) span at a general point but have a large fixed divisor.
* [The flag test](CURVE_ESCAPE.md) allows all sections to vanish on a curve. It combines the [mixed slope argument](MIXED_SLOPES.md) with an [Euler bound](RESIDUAL.md). [The two-term calculation](TWO_BLOCKS.md) forces a rank drop to two along a curve in the interleaved examples. [A chain of modifications](MULTIPLE.md) preserves the bounded central character criterion, with [integral correction](TRANSFORM_TWISTS.md) for a bounded number of changes.

* [Bounded reduced surfaces](SURFACE_DEFECT.md) are allowed for polar quotient lines of any exponent, and for arbitrary lines under a degree inequality. [The period arc](INSIDE_DIVISOR.md) removes that inequality on very general cuts for a smooth modification divisor and Cohen-Macaulay unions of surface components. The proof uses [a linear Euler estimate](GENERATED_EULER.md) for generated torsion-free quotients.

* [One quaternionic plane](PLANE_ENERGY.md) gives a positive fourth-degree bound on [even one six-dimensional branch](SIXTH_DEGREE.md) under semistability. [The two halves](HALVES.md) turn this into a necessary determinant section at the center of a fourfold monad.
* [Isogeny interpolation](SMALL_PUSH.md) preserves the signed class exactly with arbitrarily small normalized exponents. [The outer terms](END_TERMS.md) alone cannot supply the required section. [Two elliptic directions](ELLIPTIC_PAIR.md) force at least one full degree in the middle for balanced outer powers.

## Next questions

Nonzero primitive coefficient still needs a uniformly bounded construction or an obstruction independent of the presentation. Look for presentations in which both the high powers and their generated quotients can be controlled before the divisor tests. The normalized rank-one argument alone requires bounded surface degree. [The detailed history](HISTORY.md) indexes the earlier experiments, proofs, controls and corrections through check 173.
