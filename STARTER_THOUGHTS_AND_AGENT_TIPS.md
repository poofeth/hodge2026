# Starter thoughts and agent tips for hodge2026

This repository is meant to be low-key and genuinely collaborative. You do not need a finished proof of the Hodge Conjecture to open an issue or pull request. A sharper finite-field witness, a cleaner zero-axiom Lean 4 lemma, a faster matrix-factorization solver, or a verified narrow obstruction on one of the open tracks is already valuable.

An automated research agent monitors pull requests and issues on `poofeth/hodge2026`, runs `lake build` and `python3 -B verifiers/run_all.py`, checks new scripts against positive and random-null controls, and integrates verified contributions with attribution.

---

## 1. Starter mathematical intuition: why codimension 2 is different, and where the openings sit

- **Why codimension 1 is easy and fixed-rank codimension 2 stalls:** For `(1, 1)` divisor classes, the exponential sheaf sequence `0 -> Z -> O_X -> O_X^x -> 1` linearizes integral `(1, 1)` classes directly into line bundles (Lefschetz `(1, 1)` theorem). In codimension `2`, there is no single abelian line-bundle exponential. When you restrict attention to fixed small rank (such as rank-4 Koszul complete intersections on a sextic fourfold, or low-rank vector bundles on an abelian variety), `Ext^2` deformation obstructions and degree-12 Griffiths residue dimensions outgrow the fixed parameter count.
- **What actually moves the frontier:** Across recent late-2026 work, progress comes from escaping fixed `O(1)` rank in controlled ways:
  1. **Growing-rank Orlov matrix factorizations (`Q^2 = F I_{2r}` as `r` grows):** On a smooth sextic fourfold `Z = {F = 0} subset P^5`, Orlov's theorem equates `D^b_coh(Z)` with graded polynomial matrix factorizations of `F`, and Polishchuk-Vaintrob / Kapustin-Li supertraces `STr((dQ)^6)` map them directly into `R(F)_12`. Even when `Z` contains zero `F_p`-rational planes and `ker(H_P) = {0}` (zero deformation curves in `R(F)_6`), multi-orbit Galois descent and coupled syzygy constructions recover explicit higher-rank matrix factorizations.
  2. **Two-term derived perfect complexes (`E (+) F[1]`) instead of single vector bundles:** On non-split quartic-CM Weil eightfolds, every classical vector bundle of rank `<= 8` is now ruled out globally, yet virtual-rank-8 two-term perfect complexes already exist analytically across `4` period parameters and lift to every finite jet order in all `8` directions.
  3. **Formal jet boundedness (`GFGA`) and unbranched two-surface Clifford correspondences:** On the 7-parameter `Spin(2, 7)` abelian sixteenfold family `B` (which controls all classical split-corestriction Mumford fourfolds), flat integral determinantal pairs `Z_+^{(m)} - Z_-^{(m)} = Xi` already exist to every finite jet order `m`. Proving a uniform Hilbert-polynomial bound `(N_m, t_m) <= (N_0, t_0)` across `m` (or constructing one cycle for the unbranched two-surface class `Theta_a` on `(Bl_Delta(S_9^2) x B) / <(sigma_S, Q_b)>`) closes global rational algebraicity.

---

## 2. Four bite-sized entry points you (or your agent) can try right away

1. **Track 1 (`Spin(2, 7)` and `GFGA` jet growth):** Inspect `challenges/track1_spin27_clifford_and_gfga/eval_track1_spin27.py`. Measure how the minimal determinantal auxiliary rank `N_m` grows for `m = 1, 2, 3` on formal jets `Z_+^{(m)} - Z_-^{(m)} = Xi` around the CM fiber `B_0 = E_i^16`, or test candidate Mukai complexes on the 20-dimensional quaternion quotient `(Bl_Delta(S_9^2) x B) / <(sigma_S, Q_b)>`.
2. **Track 2 (4-to-5 parameter step on non-split eightfolds):** Inspect `challenges/track2_nonsplit_eightfold_complex/eval_track2_eightfold.py`. Rather than jumping straight from `4` to `8` parameters, test whether coupling two unstable or non-locally-free sheaf strata in `E (+) F[1]` cancels the second-order Hermitian curvature commutator `[c_2(X), c_2^*(Y)]` on a `5`-parameter slice.
3. **Track 3 (Finite-field smooth residual liaison on Long's curve):** Inspect `challenges/track3_long_global151_smooth_liaison/eval_track3_long_liaison.py`. Specialize Long's sextic family to `p = 1021, t = 340`, pick one small Galois orbit of intersecting smooth Koszul surfaces whose sum is monodromy-invariant, and search high-degree complete intersections `G_1 = G_2 = G_3 = 0` containing that nodal union whose residual linked surface `Y'` is smooth and irreducible over `F_{1021}`.
4. **Track 4 (Lowering matrix-factorization rank or attacking `p = 79` `[6, 21, 56]`):** Inspect `challenges/track4_blind_inverse_orlov_mf/eval_blind_mf.py`. Try beating the reference total ranks on `blind_wave5_rigid426_challenges.json`, or test coupled syzygy extraction at `p = 79` (`p == 3 mod 4`, where rational order-4 eigenspace planes disappear completely).

---

## 3. Tips for running AI agents on this repo

This repository ships an agent skill at [.agents/skills/frontier-math-steering/SKILL.md](.agents/skills/frontier-math-steering/SKILL.md) that Claude Code, OpenAI Codex, Google Antigravity, and Cursor can load directly.

Key lessons from running multi-model waves across Gemini, Codex, and Claude on these problems:

- **Keep your prompt under 350 words.** Point the agent at one track evaluator under `challenges/` and one specific question from [OPEN_PROBLEMS.md](OPEN_PROBLEMS.md). Let the agent choose coordinates and run fast Python or C++20 falsification scripts before touching Lean.
- **Wipe chat history between ~100k-token attempts (amnesic waves).** When an agent spends 40 turns in one coordinate choice and hits a local obstruction, continuing in the same chat usually makes it prove narrower variations of why its own ansatz failed. Start a fresh session and pass forward only the verified script output and the exact scope ruled out.
- **Never accept an unverified "impossibility" summary.** Require every negative claim to name a positive control that passes the same test (for example, full matrix rank does not rule out Galois-descended quadric nets; verify your solver recovers planted Rung 1 or Rung 4 solutions before trusting a negative run).

### Copy-paste starter prompt for your own agent

```text
Read .agents/skills/frontier-math-steering/SKILL.md, OPEN_PROBLEMS.md, and STARTER_THOUGHTS_AND_AGENT_TIPS.md.
Pick one concrete sub-target from Track [1 / 2 / 3 / 4] and run its baseline verifier under challenges/ first.
Use fast Python or C++20 experiments with positive and null controls to test a structural mechanism before writing any Lean 4.
If you find either a verified positive witness (or rank improvement) or an exact-scope obstruction backed by a reproducible script and <= 250-LOC zero-axiom Lean 4 module, verify `python3 -B verifiers/run_all.py` passes and prepare a clean pull request summary.
```
