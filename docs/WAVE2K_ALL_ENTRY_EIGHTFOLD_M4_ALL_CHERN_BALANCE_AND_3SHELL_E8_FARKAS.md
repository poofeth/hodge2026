# Wave 2k asymmetric all-entry eightfold `m_4 = 0` (`E^*_conn(4, 60)`), Buchweitz-Flenner higher-Chern semiregularity balance (`576 / 576`), and 3-shell `E_8` zero-prime rational Farkas impossibility

Date: 2027-01-01. Executable verification suite: `python3 -B challenges/track2_nonsplit_eightfold_complex/verify_wave2k_all_entry_m4_and_3shell_e8_farkas.py` (auto-compiling `f2a_e8_verifier.cpp` via `c++ -std=c++20 -O3`, `0` third-party dependencies, verifying the `12,567`-entry exact rational Farkas certificate in `challenges/track2_nonsplit_eightfold_complex/receipts/f2a_farkas_cert_exact.txt.gz` with unbounded Python integer arithmetic).

---

## 1. Epistemic grades and attributions

Every theorem and certificate below carries an explicit `[T1]` to `[T3]` grade from [docs/STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md](STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md):

- **`[T1]`**: Deterministic integer, rational, or `F_p` linear-algebra certificate, `__int128` orbit enumeration, and zero-prime unbounded-integer Farkas dual verification with planted-fault negative controls.
- **`[T2]`**: Complete mathematical proof for the stated family (attributing elliptic-product Fourier-Mukai equivalences to `Mukai 1981`, Theorem 2.2; stack algebraicity of relatively perfect complexes to `Lieblich`, `arXiv:math/0502198`, Theorem 4.2.1; analytic Artin approximation to `Rond`, `arXiv:1506.04717`; semiregularity of perfect complexes to `Buchweitz-Flenner`; and contrasting non-split `Q(sqrt(2), sqrt(-3))` quartic-CM eightfolds against solved split `(4, 4)` Eisenstein eightfolds in `Severn 2610.00387v2` and weak-semiregularity counterexamples on ppavs in `Tanaka 2612.11309`).
- **`[T3]`**: Conditional propagation to all powers of residual split-corestriction Mumford fourfolds outside `Zheng 2612.06044` via `Santini 2612.11244`.

---

## 2. Frontier 1A & 1B (Hypothesis `H4.2`): Unsummed `16 / 16` all-entry loop `m_4 = 0` and `576 / 576` Buchweitz-Flenner higher-Chern balance (`[T1]`/`[T2]`)

1. **All-entry unsummed `BF = Phi_2 = m_3 = m_4^{lin} = m_4^{quad} = 0` on `E^*_conn(4, 60)` (`[T1]`/`[T2]`):**
   - Coupling asymmetric twist counts `E^*_conn(4, n_2)` to `r` independent non-coboundary backward cocycles `B_1, ..., B_r in ker(M_B)` (`dim = 59`) factors through the `24 x 59` theta-derivative operator `M_T` (`rk = 19, null = 40`) with sharp Kronecker threshold `3 r > E`:
     - On **`E^*_conn(4, 36)`** (`80` twists, `c_W = 21,824`, `E = 32` summed-`i'` rows = `256` mode equations), `r = 10` is blocked (`dim N_C = 0`), `r = 11` unlocks (`null = 1`), and **`r = 12`** solves all equations to `5.87e-15` (planted fault `0.0899`) with `min ||B^2|| = 0.2334`, `delta_tot^2 = 0` (`5.35e-15`), and `dim End_{theta, slope-pres} = 1`.
     - On **`E^*_conn(4, 60)`** (`128` twists, `c_W = 49,280`, `E = 128` unsummed `(i', i)` rows = `1,024` mode equations), `r = 42` is blocked and **`r = 43`** (`43 <= 59`) solves **all `16 / 16` unsummed `(i', i)` matrix entries of `B_{12} F_{21}`, `Phi_2`, `m_3`, and separate `m_4^{lin}, m_4^{quad}`** to `1.63e-14` (planted fault `0.0437`) with `43 / 43` linear independence, `min ||B^2|| = 0.0293`, `delta_tot^2 = 0` (`3.66e-15`), and `dim End_theta = 1`.
2. **Exact Buchweitz-Flenner semiregularity identity and all-degree `576 / 576` balancing (`[T1]`/`[T2]`):**
   - Across `H^{even}(A_a x A_b)` (`dim = 625 = 1 + 12 + 58 + 144 + 195 + 144 + 58 + 12 + 1`), `rk([A X B^T]_d) = (0, 10, 51, 136, 182, 136, 51, 10, 0)` (`sum = 576`, horizontal kernel `49`), and exact exterior-algebra verification confirms **`sigma_{d-1}(o_1(kappa)) = N_kappa(ch_d) = [A X B^T]_d`** for both `K23` and `K14`. Thus any nonzero `deg >= 3` entry of `A X B^T` forces an exact **first-order (`k = 1`)** obstruction `o_1(kappa) != 0 in Ext^2(E^*, E^*)`, invariant under all connecting arrows and Massey gauges.
   - Dualization `E_sym = E (+) E^vee` kills all odd degrees (`d = 1, 3, 5, 7 -> 0`); `2`-scale pullback `[2]^* E_sym (+) (E_sym[1])^{x 256}` kills `deg = 1..5`; `3`-scale Vandermonde pullback **`(454896 [1]^* - 2187 [2]^* + 16 [3]^*) E_sym`** kills **all `576 / 576` `A X B^T` equations across `d = 1..7` and every `ch_d` (`d != 2`), leaving strictly `[ch_2]_{2,2} = 842,400 c(W_1 + W_2) != 0`** (planted `454897` fault restores `120` deg-4 and `48` deg-6 violations); and without `[m]^*` scaling on fixed `K^*_base`, a coupled 2D Galois+dual twist grid (`160` atoms, `rk = 127`) kills `deg = 3, 4` `A X B^T` while keeping `c_W` strictly free (`c_W_forced_zero = False`, whereas decoupled 1D grids force `c_W = 0`).

---

## 3. Frontier 2a (Hypothesis `H1`): Unconditional 3-shell primitive `E_8` global Levels `0..8` impossibility via `12,567`-entry zero-prime rational Farkas certificate (`[T1]`/`[T2]`)

- **Complete `__int128` orbit census and self-dual fixed point (`[T1]`):** On 3-shell primitive `E_8` (`|v|^2 in {2, 4, 6}`, `4,560` rays, `|G| = 11,520`), `5` ray orbits, `170` plane orbits (`1,232,500` planes), `2,329` admissible 3-space orbits, and `2,370` self-dual 4-space orbits prune in `4` monotone self-dual Level `2 <-> 3 <-> 4` rounds `(170, 2329, 2370) -> (72, 471, 719) -> (71, 345, 684) -> (71, 344, 683) -> (71, 344, 683)` (`467,860` planes).
- **Positive controls vs global contradiction and zero-prime exact integer Farkas certificate (`[T1]`/`[T2]`):** While `L0..L2` on `5 / 71` (`rk = 36 / 76`, `P_1 = 40, P_2 = 460`) and unpruned `L0..L3` on `5 / 170 / 2,329` (`rk = 1,653 / 2,504`, `P_1 = 40, P_2 = 460, P_3 = 2008`) are consistent, any `w >= 0` solution across Levels `0..8` (`m_0 >= 15`, arbitrary matrix loops) symmetrizes under `(U, W) <-> (W^perp, U^perp)` and `G` into `5 / 71 / 344 / 683`, where `L0..L3` (`420` `p` vars, `12,409` `tau` vars, `rk = 406`) forces **`P_1 = 0` on the entire 14D signed kernel**! The `12,567`-entry exact rational dual vector `y` (`receipts/f2a_farkas_cert_exact.txt.gz`, `343`-bit numerators, `315`-bit common denominator, `lcm_A = 42,688,800`) is verified in **zero-prime unbounded Python integer arithmetic** against the raw incidence equations with **`0 / 420` `p`-column mismatches and `0 / 12,409` `tau`-column mismatches** (planted `+1` fault: `1` `p`-mismatch and `53` `tau`-mismatches), ruling out 3-shell primitive `E_8` unconditionally over `Q` (contrasting with unrestricted rational flags in `FLAGS.md` / `ARROWS.md`, which ARE globally solvable with `p_U > 0` across all 9 layers).

---

## 4. Frontier 2b (Hypothesis `H1`): `W_1`-invisible `ch_2` completion of `Seed 1` & `Seed 2` vs Rank-1 Perturbation Rigidity and `S -> -S` Moyal parity (`[T1]`/`[T2]`)

- Adding positive integer multiplicities of the `192`-corner `W_1`-invisible `P`-centralizer orbit `orb_inv_rk6` (`rank(S + P) == 6`, `det = adj = 0`, `v_4 / v_{loA} = 9 > 3`), `orb_08`, and `orb_pcomm` (plus `-P`) completes both `Seed 1` (`1,354` corners) and `Seed 2` (`2,496` corners) into exact `6 / 7` and `7 / 7` input `ch_2` cones without altering `W_1 = ZJXJ` output (`0` neutral lines).
- However, four exact theorems bar a graded reflection or constant-bivector Moyal differential `b^2 = -o_A` on `Seed 1 / Seed 2` from spanning `5` or `6` input axes: (1) bidirectional return rank `r = rank(S_V - S_U) <= 1`; (2) **Rank-1 Perturbation Rigidity** (`rank(S_U + P) = 8 => rank(S_V + P) == 7` on every codim-1 neighbor, preventing rank-1 attachment of `W_1`-invisible corners); (3) all-corner conormal isolation of `orb_Q` (`10 / 10`) and `orb_e8h2` (`1,152 / 1,152`) plus 4-axis span failure on `192 / 192` corners of `orb_d8m1`; and (4) `S -> -S` Moyal parity (`o_{C_j}(S)` odd vs constant-bivector Moyal shift even), while 2-shell `E_8` restricted to `4` axes (`6 / 7` input) still collapses `83 -> 46 -> 28 -> 15 -> 2 -> 0` (vs `41` surviving orbits on `3` axes, matching `INVERSE.md` / `ROTATION.md`).
