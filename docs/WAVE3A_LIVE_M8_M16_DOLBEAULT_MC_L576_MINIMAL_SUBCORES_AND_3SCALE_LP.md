# Wave 3a (Neon): Live `m = 8..16` Pointwise Dolbeault Maurer-Cartan Hierarchy on `X_0`, Inclusion-Minimal `G_orth` Subcores (`Core A`, `Core B`) in `L_{576}`, and 3-Scale `SCALE_BOUND` Compression

Executable verifier: [challenges/track2_nonsplit_eightfold_complex/verify_wave3a_t4_neon.py](../challenges/track2_nonsplit_eightfold_complex/verify_wave3a_t4_neon.py)
Receipt: [challenges/track2_nonsplit_eightfold_complex/receipts/wave3a_t4_neon_receipt.json](../challenges/track2_nonsplit_eightfold_complex/receipts/wave3a_t4_neon_receipt.json)

## Epistemic tags and prior-art attribution

- `[T1]`: Exact algebraic, cohomological, or rational linear-programming identity verified from source definitions.
- `[T2]`: Direct numerical, exact rational, or finite-field computation audited with positive witnesses and planted-fault negative controls.
- `[T3]`: Bounded structural conclusion drawn from `[T1]` and `[T2]`.
- `[T4]`: Exact remaining open frontier with explicit scope.
- **Prior-art attribution:** Split Eisenstein `(4, 4)` Weil eightfolds belong to `Severn 2610.00387v2`, weak-semiregularity obstructions on abelian varieties follow `Tanaka 2612.11309`, and CM-embeddable Mumford fourfolds follow `Zheng 2612.06044`.

## 1. Frontier 1 (`Hypothesis H4.2` on Compact Eightfold `X_0 = A_a x E_omega^4`)

Replacing Wave 2z's rank-2 cohomology toy DGLA with the live pointwise Dolbeault differential graded Lie algebra on `B_P = 2 Theta_b` and `B_Q = t_{sh}^* g_Q^*(2 Theta_b)` (`chi(B_P + B_Q) = 400`) establishes four sharp results:

1. **Live `m = 8` reverse `(0, 1)` cocycle and exact leg decomposition (`[T1]`, `[T2]`):** Using exact Chern-connection torus `dbar`-Green primitives `u_k^{(P)}, u_k^{(Q)}`, every vector in the `64`-dimensional kernel `ker(d_2)` (`SVD` spectral gap `5.91e+11`) has `A_0 = A_2 = 0` (`<= 3.44e-13`) and `rk(d_2|_{legs 1,3}) = 64 / 128`, producing an explicit pointwise reverse cocycle `eta_{1, rev}` satisfying `D_Dolb(eta_{1, rev}) = 0` to **`1.77e-14`** across `25` held-out test points (`5.33e-14` quasi-periodicity; planted faults fail at `3.62`, `7.24`, and `0.67`).
2. **Three-layer Dolbeault threshold across `m = 8, 10, 12, 16` (`[T1]`, `[T2]`):**
   - *Layer 1 (`m = 8, 10` -> `12`):* Factorized direction kernel `ker(d_2|_{c (x) M_m})` is `0` at `m = 8, 10`, opens to `16` at `m = 12`, and reaches `144 = 12^2` at canonical `m = 16 = chi(B_P)`.
   - *Layer 2 (`m = 12` -> `16`):* Sub-canonical holomorphic remainder mod `span(s^{(P)}_i s^{(Q)}_j)` fails at `m = 12` (`rel_res = 0.4748`) and vanishes to **`1.41e-15`** at `m = 16`.
   - *Layer 3 (Gauge-invariant forward curvature at `m = 16`):* Eliminating diagonal gauge `X` leaves `J B_{P,0} - B_{Q,1} J = -J S_0^{(c)}(M) J + (B_{P,1} - B_{Q,0}) J`. On sheared legs (`c_0, c_2 != 0`), the `12 x 12` observability matrix `O_3 = [B; B A; B A^2]` has **full rank `12 / 12`** (`s_min >= 0.0102`), ruling out a single-cone forward cancellation. By contrast, unsheared legs `k = 1, 3` (`4.20e-15`) and **every same-Neron-Severi pure translation pair `g_Q = I_4` (`256` simultaneous unitary eigenmatrices of condition number `1.000000`, `25`-point error `2.35e-16`) solve `[D_Dolb, eta_1] + Xi_1 = 0` and `(1/2)[eta_1, eta_1] = 0` pointwise to all orders!**
3. **Matrix-valued `O(t^2)` brackets and `A_a` Kodaira-Kunneth connectivity (`[T1]`, `[T2]`):** Pure reverse `2 x 2` square cancels to `7.22e-19`; `8 x 8` holomorphic-coupled bracket `[beta_hol, eta_rev]` solves `eta_2` to `5.16e-13`; all `20 / 20` Type I `sameB` edges have strictly ample `(4, 0, 0)` sum `A_u + A_v` (proving rank-1 line bundles on `A_a` have `Ext^{<= 3} = 0` on Type I edges); and deleting all `32` shared-kernel `(2, 2, 0)` Type III edges leaves `186` edges keeping single-component `[64]` connectivity and `dim End_{F_p} = 1` (`k = 6`, `m = 20,736`, unconditional `Ext^1 >= +570,322,944` on all `15 / 15` `B`-pairs).

## 2. Frontier 2 (`Hypothesis H1` on `Spin(2, 7)` `L_{576}` Minimal Subcores & 3-Scale `X_4` Bounds)

1. **Sharp `k`-core cliffs and two `100%` inclusion-minimal `G_orth`-self-dual subcores inside `L_{576}` (`[T1]`, `[T2]`):**
   - `Subpole-deg >= 21` yields `(486, 379)` while `>= 22` collapses to `(0, 0)`; `Pole-deg >= 16` yields `(502, 433)` while `>= 17` collapses to `(0, 0)`.
   - Greedy pruning (`seed = 43179`) extracts **`Core A`** (`186 P, 124 R [67 G_orth]`, `249,888` regular vertices, `26.7x` vertex compression, `1` component, `67 / 67` and `186 / 186` 1-orbit-deletion collapse) and **`Core B`** (`DG_d4`-pinned: `359 P, 273 R [156 G_orth]`, `542,976` regular vertices, `156 / 156` and `359 / 359` 1-orbit-deletion collapse).
   - Both cores carry positive `G_orth` weights hitting exact `INCIDENCE.md` `3:1` covariance (`weighted_fracC = 0.5`), pass `SEPARATION.md` (`total_span = 18` vs `17`), and pass `NEIGHBORHOOD.md` (`rk(L) = 89`, `nullity = 1 = gauge` vs `21` without cross equations).
2. **Matched-`b` `P^2 x P^2` kernels, 3-scale `Z[T]` Bezout unit-ideal collapse, and `44.79x` `SCALE_BOUND` compression (`[T1]`, `[T2]`):**
   - Exact `Z[T]` Bezout identities prove `(G(T^a), G(T^b), G(T^c)) = Z[T, T^{-1}]` on `(1, 2, 3)`, `(1, 2, 5)`, and `(2, 3, 5)`, destroying the 2-scale Laurent ideal restriction.
   - Exact rational Simplex LP reconstruction shows 2-scale `(1 vs 2)` requires `s >= 1,004,165,325 / 899,773 = 1,116.02` (`Y_max = 26`), whereas 3-scale `(1, 3 vs 2)` compresses single-top-atom LP to `s = 5,998,848 / 397,775 = 15.08 < 17` (`u_14 = 0.347 < 1`) and honest dual-top-atom (`u_13 = 1, v_6 = 1`) rank to **`s = 239,678 / 9,619 = 24.92` (`44.79x` compression)**.

## 3. Reproduction

```bash
python3 -B challenges/track2_nonsplit_eightfold_complex/verify_wave3a_t4_neon.py
```
