# Reproduction notes

Run from this directory with Python 3.10 or newer and `c++` with C++20 support.

```sh
python3 verify_wave2k_t5k_amnesia.py
```

The verifier compiles inside a temporary directory here. It rebuilds the receipt in memory. A missing receipt is written, and an existing one must agree byte for byte. Failure of a required identity or failure to detect a planted error stops the run. No random state, network access or earlier receipt is needed for replay.

The recorded receipt SHA256 is `79549e6d23484d22c527aacd55a0381e08d1faf83122897aab4b99b1b8035eb9`.

## [T1] Data and signs

- The permitted extraction selected the expanded fields `[T3].sextic` and `[T4].P_target` from the previous receipt. The local file `pair.json` holds just the resulting two arrays, in that order. They have 21 and 1,382 terms. Its SHA256 is `445f9172f7791dac3f8583afd3f1bfc79459de5b2f7cfdcea86c4276f199a4e5`.
- Each polynomial row lists six exponents followed by the coefficient. Internal keys use five bits per exponent, with the first variable in the lowest bits. All degrees used here are below 32.
- In `[T1].matrices`, zero denotes a zero polynomial. A signed nonzero index denotes that sign times the corresponding one-based entry. The exterior basis uses bit masks with ordered bits. Even masks are 0, 3, 5, 6 and odd masks are 1, 2, 4, 7. The integer supertrace check precedes reduction in either field.
- The degree-12 binomial calculation at 97 traverses 6,188 vertices. It verifies every relation against the final representatives, tests the five adjacent transpositions on every vertex and checks the normalization. The nonzero orbit sums in the cyclic example record why the symmetry choice matters.

## [T2] Search for a coupled example

I started with the two triple products \(u,v\). Squaring the three odd ternary cubics from the report cancels the terms of type \((4,2,0)\) and adds \(24u^2\). The other triple has a factorization after subtracting \(3v^2\). The remaining form in \(u,v\) is a square precisely when \(25=-72\) in the chosen field. This explains the prime 97. The two choices of quadratic test both a transposition symmetry and a cyclic symmetry.

For each example the six entries have degrees 3, 3, 3, 3, 2, 4. Taking all multiples to degree six gives \(4\cdot56+126+21=371\) rows. The two independent checks are elimination with and without the monomial, and evaluation on the explicit dual vector. The receipt stores its nonzero values in the same exponent order as a polynomial. Interpret these as values on monomials. Each dual vector gives 34 on the product and zero on all 371 rows.

The pullback calculation enumerates monomials \(x^a Z^i A^k B^l\) with \(|a|+3i+2k+4l=6\). It checks reduction to zero for \(k+l>0\), and reduction to the determinant times \(x^a(34u)^i\) otherwise. The symmetric test also checks alternation before any reduction. The proof covers arbitrary matrix sizes in this class. The experiment supplies two coupled complete intersections. It gives no general conclusion on Pfaffian surfaces outside the class.

Three planted errors were rejected in A.

| Change | Check that failed |
|---|---|
| Add the first triple product to one mixed cubic | Matrix product |
| Insert the six-variable product into the proposed ideal | Dual annihilation |
| Add the square of the product to the character | Projection under sixth roots |

## [T3] Reconstruction and geometry

The sparse sextic suggested a search for six independent sign changes. In scrambled coordinates, the derivative at a possible negative eigendirection determines the reflection. The solver evaluates the polynomial on the grid of \(13^6\) vectors and extracts derivatives by interpolation at offsets 0 through 6. Testing on the six coordinate vectors only discards impossible candidates. Each survivor is checked by exact polynomial substitution. Rank two gave extra reflections in the last binary summand. Keeping the other ranks produced an invertible frame.

The next search divides the even exponents by two. The cubic Hessian is linear in the point. Rank one gave the six directions needed to write the cubic as a sum of cubes. Testing one pair equation at a time missed linear factors. Testing the full row space of each plane gave 648 candidates. The solver keeps independent columns and their expressions in the original list as it eliminates them.

The plane calculation is separate from the search. In `[T3].tests`, each `line_pencils` row is \([j,r,t,n,g,w]\). Here \(j,r,t\) specify the line in the notation of the report, \(n\) counts distinct nonzero coordinate directions, \(g\) is the monic affine gcd in increasing coefficient order, and \(w\) lists four tangency tests at infinity. Every \(n\) is 3 or 4, every \(g\) is \([1]\), and no \(w\) is zero. Nine evaluations suffice for interpolation. The four remaining affine values are checked independently.

## [T4] Blind trials and rank checks

The solver interface can also be used directly.

```sh
TMPDIR="$PWD" c++ -std=c++20 -O3 blind.cpp -o blind
./blind < input.txt > result.json
```

Here `input.txt` denotes a new input supplied to this interface. Give the term count of the scrambled sextic, then its seven-integer rows, then the count and rows for the scrambled degree-12 polynomial. The helper `wire` generates this format. The program rejects trailing tokens. There is no argument for the original forms, the hidden matrix or a proposed decomposition.

For replay the Python harness derives dense matrices from the seeds `blind-426-a` and `blind-426-b` by the function `scramble`. It sends only the two expanded substitutions to the subprocess. The receipt discloses the matrices under `[T4].trials` so the input hashes can be checked. The solver's entire output is the `result` object of each trial. Its `inverse_E` specifies six linear forms in the scrambled variables. Substitute these for the variables of each `atoms[i].entries` list and apply the signed templates. The `basis_index` is zero-based in the list of 199 independent columns. Only columns with nonzero weights are stored.

C++ substitutes by elementary row operations and eliminates the largest monomial first. Python substitutes by Horner evaluation and eliminates the smallest first. Python builds the whole four-variable quotient through degree 17. The verified Hilbert function is

```text
1 4 10 20 35 52 68 80 85 80 68 52 35 20 10 4 1 0
```

Tensor with the two truncated pure-power rings. For each degree-six basis monomial Python reduces its product with the target into degree 18. The hash `H_sha256` covers the resulting 426 rows of 426 residue bytes each. Elimination stores unreduced sums in 16-bit slots, using nonnegative residues. The per-slot bound \(12+426\cdot12^2=61356<65536\) precludes carries. The pencil arrays are ordered by the scalar from 0 through 12 and their atom indices are zero-based within the output.

Adding \(x_3^7\partial_2 F'\) to the first target reproduced the same solver output. Both recovered character sums also passed independent reduction. Seven planted errors were rejected in B.

| Change | Check that failed |
|---|---|
| Append a token to the two forms | Input boundary |
| Add the squared product to the first scrambled target | Membership in the 199-dimensional span |
| Use the unmixed Fermat cubic on squares | Line exclusion |
| Reverse the sign of a matrix entry | Matrix product |
| Increment the first weight | Character identity |
| Omit the determinant correction | Character identity |
| Duplicate a multiplication row | Full rank |

The two rank pencils test individual returned summands. They provide no identification of an earlier surface list. All reported equalities of recovered classes are finite-field equalities.
