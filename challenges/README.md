# Open challenges directory

Run all four challenge baseline verifiers and compile the C++20 matrix-factorization evaluator in one command from the repository root:

```bash
python3 -B verifiers/run_all.py
```

Individual challenge tracks:

1. `track1_spin27_clifford_and_gfga/eval_track1_spin27.py`: Verifies the 32x32 Pauli `Cl(2, 7)` model, `35,960`-coordinate `Pin+(2, 7)` reflection invariance of `Xi`, the unbranched two-surface Clifford identity `pr_{B,*}(Theta_a cup Theta_a) = -24 L^2 - 16 Xi`, the repaired Weierstrass K3 orientation weights `(92, -106)`, and the 512 associative triples of the level-2 `Q_8` quaternionic cocycle. Pass `--submit <json>` to check candidate 2-form decompositions of `Xi`.
2. `track2_nonsplit_eightfold_complex/eval_track2_eightfold.py`: Verifies the Newton Chern recurrence on the paired product character `8 * w42_d68`, all 25 entries and `17`-adic valuations `v_17(b_{ij}) = 1_{i<4} + 1_{j<4}` of the shifted top Chern polynomial `P(x, y)` ruling out `theta`-only linear-factor filtrations, and the 3D sphere moment invariant `E[tr A^3] = 1632`.
3. `track3_long_global151_smooth_liaison/eval_track3_long_liaison.py`: Verifies Long's curve monodromy order `486 = 3^4 * 6`, exact Chern self-intersection values `6 P . P in {125, 225, 360, 576, 648}` across the five Koszul degree types, and the `D^2 = 225` cancellation law explaining why disjoint smooth `(1, 5, 3)` conjugate unions have zero primitive class.
4. `track4_blind_inverse_orlov_mf/eval_blind_mf.py`: Compiles `blind_mf_eval_kernel.cpp` and evaluates candidate polynomial matrix factorizations `A_m * B_m = B_m * A_m = F * I_{r_m}` against `blind_wave5_rigid426_challenges.json` (`w5_rung1..w5_rung4`).
5. `track5_dwork_level4_and_monic_fano/eval_track5_dwork_level4.py`: Verifies the `1,170` persistent Dwork sextic fourfold `(2, 2)` classes across `750` pure blocks (`360` explicit size-1 `G_D`-character blocks), exact `16 x 16` Clifford vanishing of all length `c = 4` Koszul degree-12 supertraces, degree `7..10` Gorenstein colon-ideal Hilbert escape slacks (`-15 -> +90 -> +222 -> +346`), and weighted Griffiths decompositions for `55`-parameter and `20`-parameter monic Fano covers.
6. `track6_nl_divisor_and_sparse_s9_sp8/eval_track6_nl_and_sp8.py`: Verifies exact `Spin(9)` physical rigidity (`32 + 32 + 8 - 72 = 0`), full `36 / 36` infinitesimal `Sp_8` open-orbit parabolic flag rank (`(1, 2, 3, 4)` vs `(2, 4, 6)` and `(1, 3, 4)` vs `(1, 2, 4, 6, 7)`), the `2 -> 12 -> 14,400` Hodge inflation profile on square-class rank-8 Noether-Lefschetz divisors `D_v`, and the `det_K = 4352^2` split-norm closure of `Omega_K in H^{4,4}(A_8, Q)` across all `8` parameters of Track 2.
