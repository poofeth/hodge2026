# Lab notes

I worked in the requested directory from the problem statement. The calculations use Python standard library code and portable C++20. No other wave directories or external data were used.

## Replay

Use Python 3.10 or newer. By default the verifier calls c++ with -std=c++20 -O3 -pthread. Set CXX to a compiler executable to change it.

```sh
python3 verify_wave2j_t5j_amnesia.py
CXX=clang++ python3 verify_wave2j_t5j_amnesia.py
```

The usual run builds the C++ program in a temporary directory, computes the results, and checks the parsed JSON for equality. The optional --write flag replaces the reference receipt after the checks. The proof arguments, including the group and function field arguments, are in REPORT.md. The verifier checks their explicit arithmetic inputs and witnesses.

For a fresh search use the following command.

```sh
python3 search.py
```

The search prints the branch matrix, the candidate counts, and improving selections. The final line gives a surface list. The search and verification are separate. The random shuffle implementation and the order of thread completion can change which full rank subset appears. Verification always uses the same 14 surfaces.

## [T1] Even symmetry

The group of even pair flips together with a rotation preserves the signs of the volume form. The unexpected restriction comes from the three nontrivial flip characters. A full orbit in a three-generator ideal would force a plane. In degree three the product of the three differences is still possible after the character test. Comparing the last two coefficients along the kernel of the two quadratic equations rules it out. The script checks all three rotation eigenvectors modulo each prime. The report explains why they suffice regardless of the coefficients of the two quadrics.

## [T2] Nonmonomial search

Splitting the six variables into triples gives a useful starting point. The identity for three cubes rewrites each triple sum of sixth powers as a quadric times a quartic plus three times the squared product. The two remaining products give a binary quadratic with discriminant 64. I tried mixing the resulting cubic factors with multiples of both quadrics. The trace vanished for a structural reason. Both products remain in the six-entry ideal.

The exterior masks used by dwork.py are 0, 3, 5, 6 in even degree and 1, 2, 4, 7 in odd degree. The change of bases is block diagonal and constant. Thus conjugating the differential also conjugates its derivative. The polynomial determinant can be large before reduction.

| Prime | Minimum terms per entry | Maximum terms per entry | Terms in the determinant | Trace under lambda | Nonzero control |
|---|---|---|---|---|---|
| 31 | 145 | 160 | 4349 | 0 | 12 |
| 61 | 150 | 161 | 4393 | 0 | 25 |
| 67 | 146 | 161 | 4354 | 0 | 65 |
| 73 | 154 | 161 | 4392 | 0 | 63 |

The nonzero control takes the six entries in order to be the cubes of the six variables. Their determinant is 729 times the squared coordinate product. This tests the trace and functional normalization only. Its potential differs from the specified Dwork sextic.

The separate component proof arose from asking whether factoring the restriction to two other plane curves could change the result. For nonconstant ratios on both curves, the scale equation still has degree six after adjoining both sixth roots. In the constant case the swap fixes every surviving component. Surfaces projecting dominantly onto a whole projective plane in at least one triple fall outside this test for that partition.

## [T3] Choosing the four-variable form

I wanted a plane certificate that avoided large elimination matrices. Separating two sixth powers reduces the problem to a surface in projective three-space. Squaring coordinates maps a possible line to either a line or a plane conic on a smooth cubic surface. Both can be tested with small matrices.

I used rows with one zero and three cube roots of unity for the branch matrix. This makes each branch section smooth and encourages repeated directions when restricting the rows to cubic planes. After normalizing projective rows there are 36 choices. Fixing the first row to (0,1,1,1) gives 6,545 four-row subsets. The test on the 27 lines left 740, including possible singular matrices. Invertibility and the smoothness tests left 108. I took the lexicographically largest row set among those with the most lines having three directions. Its 27 conic tests passed. I did not need to run the conic tests on every other survivor.

For each line the receipt lists the four quartics that must vanish together, their monic gcd, and four values at infinity. The coefficient of degree four equals the value at infinity. Interpolation uses five values with three more checks in the affine chart. The absence of common roots follows from the polynomial gcd.

## [T4] Finding the cycles and checking rank

The starting list uses 15 matchings of six indices and 27 choices of cube roots for each matching. On each of the resulting 405 planes in the Fermat cubic fourfold, the six original squares restrict to linear forms. Two proportional forms with a square ratio allow a choice of linear factor. I kept disjoint splits, required every repetition to split over the ground field, and used both signs. I kept forms in general position and allowed dependent triples when the last two coordinates split together. This retained 90 surfaces of type (2,2,2), 324 of type (1,2,2), and 252 of type (1,1,2).

An early calculation used parity projections of signed component differences. That result motivated computing every actual determinant separately. In the latter calculation a trial with only the smooth candidates gave rank 422. The extra cone classes made full rank possible. The rank 422 trial gives no upper bound for other selections.

The optional program thin.cpp shuffles the 666 candidates in 42 seeded trials. Starting at size 20 it tests successive prefixes until one has rank 426. It then drops individual summands whenever rank 426 survives. This is a search heuristic. No minimality statement follows. In my replay the selected zero-based indices in generation order were

```text
518 35 263 224 80 245 476 308 134 290 456 638 275 191
```

The verifier takes all coefficients equal to one. Deleting one summand at a time in report order gave the following direct ranks.

```text
424 422 423 422 422 423 423 422 423 422 421 424 423 421
```

algebra.py uses six five-bit exponent slots. No exponent in the calculations reaches 32. Each receipt term is a list of the six exponents followed by a coefficient in the range 1 through 12. The polynomial P_target is an explicit representative before Jacobian reduction. The list trace_top specifies the top linear functional by its nonzero values, and moment gives its values after multiplication by P_target. The latter has 1,000 nonzero entries.

quotient.cpp reads only the expanded sextic and the expanded class. It uses ordinary exponent arrays and separate elimination for each homogeneous degree of the four-variable block. It does not read the Python top functional, pairing, or pivots. The rank on the source polynomial ring is 426 in both calculations.

## Controls

Positive checks include the two factorization products, the homotopy, the calibrated nonzero trace, both geometric image types, fourteen individual ranks, fourteen self-pairings, 51 pairings of disjoint surfaces, both full ranks, and all degree six Jacobian generators. The nine planted faults must fail for the specified reasons.

| Fault | Expected detection |
|---|---|
| Add a constant to one matrix entry | The square differs from the potential |
| Change one entry of the homotopy | The anticommutator fails |
| Add the squared coordinate product to the determinant | The lambda value changes |
| Replace the first branch row by four ones | A coordinate vertex is singular |
| Use the identity branch matrix | A cubic line has only two directions |
| Use four tangent rows in the first pencil | The four quartics have a common finite root |
| Increment the first split coefficient | The linear factors give the wrong quadric |
| Change the moment of the twelfth power of the first variable | A Jacobian relation fails |
| Omit the first surface | Both ranks drop to 424 |

The rank and geometric results concern the stated finite field example and its geometric fibers. I make no lifting claim and no general nonexistence claim for Problem A.
