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
