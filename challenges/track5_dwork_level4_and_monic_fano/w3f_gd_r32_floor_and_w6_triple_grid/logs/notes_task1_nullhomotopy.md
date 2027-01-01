# Wave 3f, Task 1, third item: machine verification of the null-homotopy statement of Wave 3e, Section 4.5

Worker notes. Files: `lib/gdnullhom.py`, `verify_gd_nullhomotopy_w3f.py`, `data/gd_nullhom_biplane16.json`, `data/gd_nullhom_solutions.json`, `receipts/verify_gd_nullhomotopy_w3f*.json`, `logs/gd_nullhom_*`, `scratch/nh_*.py`.

Tags: `[T1]` exact proof or deterministic certificate; `[T2]` exact computation over finite fields (`F_61`, `F_73`, and `F_97` for one control); `[T3]` open; `[T4]` remark.

## 0. Result in one paragraph

The statement "`A' B + A B' = P I`, `B' A + B A' = P I` implies `P ch(A, B) = 0` in `R(F_psi)_18`, hence `lam_psi = 0`" is reduced to one exact polynomial identity (the Lemma below), which is proved in general `[T1]` and machine-checked as an identity of polynomials on small objects and as an exact membership in `J(F_psi)` on every explicit object of Waves 3b to 3e (`330` random odd endomorphisms in full mode, all in `J`, `300` of the resulting polynomials nonzero) `[T2]`. The chain is verified at `psi = 5/3` on eight objects of rank `32` and `48` and two gauge-scrambled copies, at both primes: the tangent system is solved, `Q Q' + Q' Q = P id` is checked exactly, and `P ch` reduces to `0`. On all these objects the Kapustin-Li polynomial vanishes identically, so there the conclusion holds in its trivial form; the chain with `ch != 0` is verified on the Dwork quartic pencil (an elliptic curve that exists for every `psi`: `ch != 0` in `R_4`, `P ch = 0` in the socle, `lam = 0`) and on the Fermat-plane factorisation with other null-homotopic sextics. Controls with `lam != 0`: the Kummer biplane at `psi = 0` (`lam_0 = 19` and `61`, tangent system inconsistent with rank `161` against `162`, `P ch = lam_0 P^3 != 0`), the Fermat plane, a line on the Fermat quartic. Six planted faults are detected; one fault named in the brief (dropping the antisymmetrisation) is NOT a fault of the Lemma, for a reason given in Section 2, and is detected through the comparison with the Kapustin-Li class instead. Quick mode: `8 / 8` checks, `4.9 s` of CPU on the node, `8.4` to `9.5 s` of CPU on the laptop. Full mode: `8 / 8`, `35.6 s` of CPU on the node.

## 1. Definitions and normalisations

`S = k[x_0, .., x_(n-1)]`, `n` even, `F` a form, `(A, B)` a matrix factorisation of rank `r`, `A B = B A = F I_r`.

- `Q = [[0, A], [B, 0]]`, an odd `2r x 2r` matrix (block off-diagonal), `Q^2 = F`. Rows `0..r-1` are the row generators, rows `r..2r-1` the column generators.
- `D_i = dQ / dx_i` (odd). Differentiating `Q^2 = F`: `D_i Q + Q D_i = F_i`, `F_i = dF / dx_i`.
- `str(M) = Tr(M_00) - Tr(M_11)` for a block matrix. For odd `X, Y`: `str(X Y) = -str(Y X)`; if one of them is even, `str(X Y) = str(Y X)`.
- `Theta = sum over sigma in S_n of sgn(sigma) D_sigma(0) ... D_sigma(n-1)` (even). `Psi_i = sum over arrangements pi of {0..n-1} - {i} of sgn(pi) D_pi(0) ... D_pi(n-2)` (odd), the sign taken relative to the increasing arrangement.
- Boundary-bulk map on even matrices: `tau(alpha) = -(1/720) str(alpha Theta)` (for `n = 6`). Then `tau(id) = -(1/720) str(Theta) = -(2/720) Tr(Theta_00)`, which is the Kapustin-Li class `kl_class` of `lib/dwork_kl.py` (`Tr(Theta_11) = -Tr(Theta_00)` by cyclicity, a 6-cycle being odd). Checked: `tau(id)` equals `kl_class` as polynomials on the Fermat-plane factorisation (`125` terms) and equals the recorded `lam_0 P^2` on the Kummer biplane (`H7`).
- Odd endomorphism `h = [[0, h0], [h1, 0]]`, `h0` shaped like `A`, `h1` like `B`; `Q h + h Q = diag(A h1 + h0 B, B h0 + h1 A)`. A first-order deformation `(A', B')` along `F + eps m` is the odd matrix `Q' = [[0, A'], [B', 0]]` with `Q Q' + Q' Q = m id`.
- For a graded `G_D`-equivariant factorisation with row types `(b_i, rho_i)` and column types `(a_j, kappa_j)`, an odd `h` has degree shift `t` and character twist `chi` if `h0_ij` lies in degree `b_i - a_j + t` and character `rho_i - kappa_j + chi`, `h1_ji` in degree `6 - (b_i - a_j) + t` and character `kappa_j - rho_i + chi`. `(t, chi) = (0, 0)` is the shape of `Q` and of `Q'`. Then `Q h + h Q` has the same shift and twist, and `str((Q h + h Q) Theta)` lies in the isotypic component of `chi` in `S_(18 + t)`.

## 2. The Lemma and the chain `[T1]`

Lemma. For every odd matrix `h` (no grading, no equivariance, any commutative coefficient ring):

    str((Q h + h Q) Theta) = str(h (Q Theta - Theta Q)) = n sum_i (-1)^i F_i str(h Psi_i).

In particular `tau(Q h + h Q)` lies in the Jacobian ideal `J(F)`: the boundary-bulk map kills null-homotopic endomorphisms.

Proof. `h Theta` and `Q` are odd, so `str(Q h Theta) = -str(h Theta Q)`, which gives the first equality. For the second, move `Q` through a product with `Q D_a = -D_a Q + F_a`:

    Q D_a0 D_a1 ... D_a(n-1) = sum_k (-1)^k F_ak prod_{j != k} D_aj + (-1)^n D_a0 ... D_a(n-1) Q.

With `n` even, `Q Theta - Theta Q = sum_sigma sgn(sigma) sum_k (-1)^k F_sigma(k) prod_{j != k} D_sigma(j)`. Fix `i = sigma(k)` and let `pi` be the arrangement of the other indices. Moving `i` to the front costs `(-1)^k`, and `sgn(i, pi) = (-1)^i sgn(pi)`, so `sgn(sigma) (-1)^k = (-1)^i sgn(pi)`, independently of `k`; the `n` positions `k` give the same term. Hence `Q Theta - Theta Q = n sum_i (-1)^i F_i Psi_i`.

Remark (why "no antisymmetrisation" is not a fault of the Lemma). The displayed formula shows `Q M - M Q in J(F) Mat` for EVERY product `M` of an even number of the `D_i`. So `str((Q h + h Q) M)` lies in `J(F)` term by term; the antisymmetrisation is needed for `tau(id)` to be the Kapustin-Li class, not for the vanishing on null-homotopic endomorphisms. Checked: the single product `D_0 D_1 D_2 D_3` on the Dwork quartic object gives a polynomial of `112` (`109`) terms in `J` (`H1`, case `single_product_remark`); the symmetrised sum changes `tau(id)` (`H8`, fault a1).

Chain. `tau` is `S`-linear (`tau(m alpha) = m tau(alpha)`, immediate from the definition; `H3`). If `Q Q' + Q' Q = m id` then `m ch = tau(m id) = tau(Q Q' + Q' Q)` lies in `J(F)`. For `F = F_psi`, `m = P`: `P ch(A, B) = 0` in `R(F_psi)_18`. No equivariance is used up to here.

Invariant part. `P` is `G_D`-invariant, so the invariant part of `P ch` is `P` times the invariant part of `ch`. `R(F_psi)_12^(G_D)` is one-dimensional, spanned by `P^2` (`H6`), so the invariant part of `ch` is `lam_psi P^2`, and `lam_psi P^3 = 0` in `R(F_psi)_18`. `P^3 != 0` there for `psi^6 != 1` (`H6`). Hence `lam_psi = 0`. In characteristic `0` the two facts about the invariant ring are classical (every invariant monomial reduces to a power of `P` by `x_i^6 = psi P` modulo `J`, and `Hess(F_psi) = 30^6 (1 - psi^6) P^4` modulo `J` generates the socle); here they are computed modulo `61` and `73` at `psi = 5/3` and `psi = 2` `[T2]`, the Hessian identity included.

Contrapositive and the role of equivariance. The map `h -> Q h + h Q` preserves the shift `t` and the twist `chi`, and every monomial coefficient of a general graded odd `h` belongs to exactly one pair `(t, chi)`. So the linear system `Q h + h Q = P id` for a general `h` is the direct sum of the twisted systems, and the right hand side lives in the block `(0, 0)`. Therefore: the equivariant tangent system of Wave 3b (`lib/gddeform.py`) is solvable if and only if multiplication by `P` is null-homotopic at all. No averaging and no roots of unity are needed for this. Checked on sampled twists on the biplane (`756` and `1073` entries of `Q h + h Q` in the predicted components, `H7`); the general shift-0 system there has `28672` unknowns, the `(0, 0)` block `192`.

What is proved and what is computed. The Lemma and the chain are identities over any commutative ring in which the normalisation constant is invertible: `[T1]`, written proof above, machine-checked as exact polynomial identities on the instances of `H1`. Everything about specific objects (solvability of tangent systems, values of `ch`, `lam`, dimensions of pieces of `R(F_psi)`) is exact computation modulo `61` and `73` `[T2]`.

## 3. Method

- Symbolic engine: polynomials as dictionaries, sparse polynomial matrices, `Theta` and `Psi_i` by the recursion `M[S] = sum over pairs P in S of sgn (D_a D_b - D_b D_a) M[S - P]` (`105` matrix products for `n = 6`). Used for all objects of rank at most `16` and for every identity "as polynomials".
- Numeric engine: all matrices are evaluated at `N` random points of `F_p^6` (`N = 112` in quick mode, `150` in full mode) and multiplied with numpy (`float64` holding integers below `2^53`, so every product is exact; the engine is compared with the symbolic one on the biplane in `H1`). The polynomial `T_h = str((Q h + h Q) Theta)` is then recovered EXACTLY: it lies in one isotypic component of `S_(18 + t)` (at most `84` monomials, the invariant component in degree `18`), and it is the unique polynomial with these monomials taking the computed values; the linear system is overdetermined (at least `28` more points than monomials) and its consistency is part of every check.
- Membership in `J(F_psi)`: `J` is stable under `G_D`, so a polynomial is reduced one isotypic component at a time against the echelon basis of `{m (x_i^5 - psi P_i)}` in that component (exact linear algebra modulo `p`, matrices of size about `200 x 90` at most). The same code gives the dimension of every isotypic component of `R(F_psi)_d`, hence the Hilbert function.
- Null-homotopy systems: all coefficient equations of `A h1 + h0 B = m I`, `B h0 + h1 A = m I` with prescribed monomial supports, reduced in chunks against a running echelon basis; a particular solution (free unknowns `0`) or the inconsistency (a pivot in the right hand side column). Every solution is re-verified by exact polynomial matrix multiplication.
- Random odd `h`: random coefficients on every monomial of every cell of the twisted shape `(t, chi)`; `chi` is `0` or chosen so that at least one cell is nonempty. Every odd `h` is a sum of such pieces and `tau(Q h + h Q)` is linear in `h`, so nothing is lost by testing twisted pieces. Seeds are fixed; the runs are deterministic.

## 4. Objects

| Name | Object | Rank | `psi` |
| :--- | :--- | :--- | :--- |
| `kummer16_psi0` | Kummer `(16, 6, 2)` biplane factorisation of the Fermat sextic (Wave 3) | `16` | `0` |
| `koszul32_111111` | Euler Koszul factorisation `K(1,1,1,1,1,1)`, `prod x` on the Jacobian side of `x_0` | `32` | `5/3` |
| `koszul32_123333` | generalised Koszul factorisation `K(1,2,3,3,3,3)` | `32` | `5/3` |
| `kummer32_U0`, `_U01`, `_U012` | Kummer extensions `Q (x) (x_U, -6 psi x_(U^c))`, `U = {0}`, `{0,1}`, `{0,1,2}` (Wave 3c) | `32` | `5/3` |
| `rank48_c222_222_k1233` | `C_3(2,2,2; 2,2,2) (x) K_4(1,2,3,3)` (Wave 3e, gradable) | `48` | `5/3` |
| `rank48_c123_222_k1233` | `C_3(1,2,3; 2,2,2) (x) K_4(1,2,3,3)` (fails the Wave 3c gate, gradable after the slice) | `48` | `5/3` |
| `rank48_c114_114_k2233` | `C_3(1,1,4; 1,1,4) (x) K_4(2,2,3,3)`, `prod x` on the deformed cycle | `48` | `5/3` |
| `..._gauged` | `koszul32_123333` and `rank48_c123_222_k1233` after `8` random elementary unipotent gauge moves (Theorem 14 of Wave 3e) | `32`, `48` | `5/3` |
| Fermat plane | Koszul factorisation of `F_0` on `x_0 = eta_0 x_1, x_2 = eta_1 x_3, x_4 = eta_2 x_5`, `eta^6 = -1` (not `G_D`-equivariant) | `4` | `0` |
| Dwork quartic object | `n = 4`: `F = sum x_i^4 - 4 psi x_0 x_1 x_2 x_3 = (A + i B)(A - i B) - 2 (C - k D)(C + k D)`, `A = x_0^2 + x_1^2`, `B = x_2^2 + x_3^2`, `C = x_0 x_1 + psi x_2 x_3`, `D = x_2 x_3`, `k^2 = psi^2 - 1`; Koszul rank `2` on the quartic elliptic curve `V(A + i B, C - k D)` | `2` | `2` |
| Fermat quartic line | `n = 4`: Koszul rank `2` on `x_0 = zeta x_1, x_2 = zeta^3 x_3`, `zeta^4 = -1` (`p = 73, 97`) | `2` | `0` |

Every object is checked to satisfy `A B = B A = F I` exactly before use; the types of the equivariant objects are reconstructed from the entries and every entry is checked against them.

## 5. Results (full mode on the node; the quick mode numbers are in the receipts)

### H1: the Lemma as a polynomial identity (symbolic)

`26` cases (`13` per prime), all `26` identities hold exactly, `22` polynomials nonzero.

| Case | Degree of `T_h` | Terms of `T_h` (`p = 61`, `73`) |
| :--- | :--- | :--- |
| `n = 2`, rank `1`, `F = x y (x^2 + y^2)` | `7` | `8`, `8` |
| `n = 4`, random quartic Koszul rank `2`, shifts `-1, 0, 1` | `7, 8, 9` | `118 / 161 / 218`, `119 / 163 / 217` |
| `n = 4`, Dwork quartic object | `8` | `100`, `98` |
| `n = 6`, Fermat plane, sparse `h`, shifts `-1, 0` | `17, 18` | `2526 / 4268`, `2451 / 3997` (all in `J(F_0)`) |
| `n = 6`, Kummer biplane, twisted `h`, five twists | `17..20` | at most `6` (four of the ten are the zero polynomial) |

On the biplane the numeric engine with interpolation returns the same polynomial as the symbolic computation in all ten cases.

### H2: S1 on the Dwork objects

`11` objects, two primes, shifts `t = 0, -1, 1, -2, 2` (degrees `16..20`), three twists per shift: `330` random odd `h`. In every case the interpolation is consistent, `T_h` lies in `J(F_psi)`, and the right hand side of the Lemma agrees at all `150` points. `300` of the polynomials are nonzero; `151` of them lie in components where `R(F_psi)` is nonzero, so that membership in `J` is a condition and not automatic. Largest polynomials: `84` terms (Euler Koszul, the full invariant component of `S_18`), `32` terms (gauged rank `48`).

### H3: linearity

`tau(m alpha) = m tau(alpha)` as polynomials on the Dwork quartic object and at all points on the biplane, both primes.

### H4: the chain at `psi = 5/3`

| Object | unknowns | equations | rank | tangent dimension | monomials of `Q'` |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `koszul32_111111` | `3052` | `7665` | `2246` | `806` | `40` |
| `koszul32_123333` | `544` | `2128` | `465` | `79` | `32` |
| `kummer32_U0` | `640` | `2464` | `545` | `95` | `224` |
| `kummer32_U01` | `480` | `1984` | `416` | `64` | `224` |
| `kummer32_U012` | `448` | `1792` | `385` | `63` | `224` |
| `rank48_c222_222_k1233` | `768` | `3456` | `673` | `95` | `192` |
| `rank48_c123_222_k1233` | `864` | `3744` | `753` | `111` | `192` |
| `rank48_c114_114_k2233` | `872` | `3736` | `761` | `111` | `112` |
| `koszul32_123333_gauged` | `544` | `2128` | `465` | `79` | `32` |
| `rank48_c123_222_k1233_gauged` | `864` | `3744` | `753` | `111` | `284` (`p = 61`), `216` (`p = 73`) |

The numbers are the same at both primes and reproduce the earlier records (tangent dimension `806` of Wave 3b; `448 / 480 / 640` unknowns and `1792 / 1984 / 2464` equations of Wave 3c; tangent dimensions `95, 111, 111` of Wave 3e). For all `20` object-prime pairs: the system is solvable; `Q Q' + Q' Q = P id` holds exactly (polynomial matrix products); evaluated at the points, `Q Q' + Q' Q` is `P(x)` times the identity; `tau(Q Q' + Q' Q)` computed from the definition equals `P tau(id)` as a polynomial and lies in `J(F_psi)_18`; `lam = 0`.

Plain statement of what this shows. On every one of these objects `str(Theta)` is the zero polynomial, also on the two gauge-scrambled copies, so `ch = 0` already as a polynomial and `P ch = 0` is trivially true there. (For a tensor product with a rank-one factor in a single variable this is forced: the supertrace of `(dQ)^6` factors into the supertraces of the factors in their own variables, and the supertrace of an odd matrix is `0` `[T4, sketch]`; for the Kummer extensions it is the computed fact.) The non-trivial content of `H4` is therefore the existence and exact verification of the null-homotopy `Q'`, and the agreement of the engine with the chain. A factorisation of the sextic at `psi = 5/3` with `ch != 0` in `R(F_psi)_12` and `P` null-homotopic was not available; none of the explicit objects of Waves 3b to 3e has a nonzero Kapustin-Li polynomial at `psi != 0`.

### H5: the chain with `ch != 0`

(a) Dwork quartic K3 pencil, `psi = 2`, `p = 61, 73` (both need `i` and `sqrt(3)`; `psi^4 != 1`). The elliptic curve `V(A + i B, C - k D)` lies on the quartic for every `psi`, so the derivative of the family gives `Q'`: `Q Q' + Q' Q = P id` with `Q' = (dQ / dpsi) / (-4)`, checked exactly; the general graded system (no equivariance, `80` unknowns, `280` equations, rank `73`, tangent dimension `7`) is solvable and its solution is checked too. `ch` has `4` terms and is NOT in `J_4` (`dim R_4 = 19`, the invariant part has dimension `1`); its non-invariant part is nonzero in `R_4`, its invariant part is zero, so `lam = 0`; `tau(Q Q' + Q' Q) = P ch` as polynomials; `P ch` lies in `J_8`; `P^2 != 0` in the socle `R_8` (dimension `1`). This is the statement of Section 4.5 with a nonzero class, one dimension down.

(b) Fermat plane, `n = 6`. `N_k = dQ / dv_k` and `M_k = dQ / du_k` are constant odd matrices with `Q N_k + N_k Q = u_k`, `Q M_k + M_k Q = v_k`. For `m = u_k g` (`g` a random sparse quintic) and `m = v_k l` (`l` a random linear form), `k = 0, 1, 2`, both primes (`12` cases): the homotopy `g N_k` or `l M_k` is checked exactly, `ch` (`125` terms) is not in `J_12`, `tau` of the homotopy equals `m ch` as polynomials, `m ch` is a nonzero polynomial and lies in `J(F_0)_18`. The sextics `m` are the directions `F_0 + eps m` along which the plane deforms.

### H6: the invariant ring

At `psi = 5/3` and `psi = 2`, `p = 61` and `73`: `dim R(F_psi)_(6k)^(G_D) = 1, 1, 1, 1, 1, 0` for `k = 0..5`; `P^k != 0` for `k <= 4` and `P^5 = 0`; the `28` invariant monomials of degree `12` reduce to `1, psi, psi^2, psi^2` times `P^2` for `P^2`, `x_i^7 P_i`, `x_i^12`, `x_i^6 x_j^6` (the formula of `lam_psi` in `lib/dwork_kl.py`); `Hess(F_psi)` (`57` terms) equals `30^6 (1 - psi^6) P^4` modulo `J`. At `psi = 5/3` the Hilbert function of `R(F_psi)` in degrees `6, 12, 18, 24, 25` is `426, 1751, 426, 1, 0`, computed as the sum over the isotypic components (`14` orbits of characters under permutations of the variables per degree, `13` in degree `25`; in degrees `12` and `18` also as the plain sum over all `1296` characters). `psi^6 - 1` is `57` modulo `61` and `69` modulo `73`. Control at `psi = 1`: the invariant part has dimension `1` in every degree `0, 6, .., 36`, `P^5 != 0`, and the Hessian lies in `J`.

### H7: controls with `lam != 0`

- Kummer biplane, `psi = 0`: `ch = lam_0 P^2` with `lam_0 = 19` (`F_61`) and `61` (`F_73`), equal to the Wave 3 record; the equivariant tangent system has `192` unknowns, `704` equations, rank `161`, augmented rank `162`: inconsistent (tangent dimension `31`, the gauge dimension of Wave 3b); `P ch = lam_0 P^3`, which is a standard monomial of `R(F_0) = k[x] / (x_i^5)`, so `P ch != 0` in `R(F_0)_18`. By the Lemma `P` is not null-homotopic, and by the twist decoupling of Section 2 the inconsistency of the `192`-unknown block is the inconsistency of the general `28672`-unknown system.
- Fermat plane: `ch` is not in `J_12`; its invariant part is `lam P^2` with `lam = 3` (`F_61`) and `65` (`F_73`); `P ch` is not in `J_18` (remainder of `27` terms); `P` is not in the ideal `(u, v)` (restricted to the plane, `P` is a nonzero multiple of `x_1^2 x_3^2 x_5^2` and `(u, v)` becomes `(x_1^5, x_3^5, x_5^5)`), which is the standard criterion for a Koszul factorisation. The direct linear system for the plane (`5872` unknowns, `27384` equations without equivariance) was not run.
- Line on the Fermat quartic (`n = 4`, `p = 73, 97`, since `zeta^4 = -1` has no solution in `F_61`): `ch` not in `J_4`, `P ch` not in `J_8`, and the general graded system `Q h + h Q = P id` (`96` unknowns, `304` equations) has rank `81` against `82`: inconsistent.

### H8: planted faults (`p = 61`)

| Fault | Outcome |
| :--- | :--- |
| a1: symmetrised sum (all signs dropped) in place of `Theta` | not visible to S1 (Section 2); detected because `tau(id)` is no longer the Kapustin-Li class: on the Fermat plane it differs from `kl_class` by a polynomial outside `J_12`, on the biplane `lam_0` becomes `0` instead of `19` |
| a2: trace in place of the supertrace | `2` of `4` random `h` on the Euler Koszul object give a polynomial outside `J` |
| b1: `Q h - h Q` in place of `Q h + h Q` | `4` of `4` outside `J` |
| b2: one coefficient of the stored `Q'` changed | `Q Q' + Q' Q = P id` fails |
| c: one coefficient of the biplane factorisation changed | `A B = F I` fails |
| d: reduction modulo `J(F_(psi + 1))` | `4` of `4` outside that ideal |

## 6. Not done, and caveats

- No factorisation of the sextic at `psi = 5/3` with a nonzero Kapustin-Li class was available, so the implication "`P` null-homotopic implies `lam = 0`" is exercised with `ch != 0` only on the quartic pencil and with other multipliers on the Fermat sextic; on the sextic at `psi = 5/3` it is verified on objects whose class vanishes identically.
- The general (non-equivariant) homotopy system was solved only where it is small (quartic objects). For the biplane it is reduced to the equivariant block by the twist decoupling (an exact argument, with a sampled machine check); for the Fermat plane the ideal criterion is used.
- `[T2]` throughout for the object-specific numbers: two primes, `psi = 5/3` and `psi = 2`. The invariant-ring facts are classical in characteristic `0` but are not re-proved here beyond the computation.
- Random `h` are dense in their twisted shapes; for the Kummer-type objects these shapes are thin (few monomials per cell), so the polynomials `T_h` have few terms there. The Euler Koszul object and the Fermat plane give dense tests.

## 7. Timings and reproducibility

| Run | checks | wall | CPU |
| :--- | :--- | :--- | :--- |
| quick, node (Linux x86_64, Python 3.10.12, numpy 1.26.4; load about 94 on 48 threads) | `8 / 8` | `15.9 s` | `4.9 s` |
| full, node | `8 / 8` | `100.4 s` | `35.6 s` |
| quick, laptop (Darwin arm64, Python 3.12.7, numpy 2.2.6; load about 250 on 16 cores, a 7 percent share of one core) | `8 / 8` | `133.7 s` | `9.5 s` (an earlier run: `57 s` wall, `8.4 s` CPU) |

The node and the laptop produce the same polynomials (identical term counts in all `26` cases of `H1`, identical ranks everywhere) with different Python and numpy versions and architectures. `receipts/verify_gd_nullhomotopy_w3f_full.json` is the node run; `receipts/verify_gd_nullhomotopy_w3f_quick.json` and `receipts/verify_gd_nullhomotopy_w3f.json` are the latest laptop quick run; `logs/gd_nullhom_node_quick_receipt.json` is the node quick run. The stored solutions `data/gd_nullhom_solutions.json` (written by `--store` in full mode on the laptop) are used by quick mode for the Euler Koszul object only when present; full mode solves every system again, and the node full run reproduced the same ranks. The verifier needs numpy and the pure Python helpers `lib/gdtypes.py`, `lib/kummer32.py`, `lib/gdtensor.py`, `lib/gdenum_ref.py`, `lib/gdenum_ss_ref.py`, `lib/dwork_kl.py`; no compiled kernel.

Process notes. (i) The first version imported `lib/gddeform.py` for the type reconstruction, which imports `lib/hlib.py` and compiles the two C++ kernels at import time; the reconstruction is now in `lib/gdnullhom.py`. (ii) numpy with the Accelerate BLAS prints spurious floating point warnings in `matmul` on this laptop; the products are exact (integers below `2^53`) and are compared with the symbolic engine, and the warnings are silenced in one helper. (iii) The planted fault "no antisymmetrisation" of the brief passed S1 at first; the reason is the Remark of Section 2, not an error of the test.
