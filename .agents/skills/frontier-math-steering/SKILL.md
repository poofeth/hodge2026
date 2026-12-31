---
name: frontier-math-steering
description: >-
  Non-overdetermined prompt steering, amnesic wave design, pre-proposal kill checks,
  and micro-modular zero-axiom Lean 4 formalization guidelines for open frontier
  mathematics (including the Hodge Conjecture tracks in poofeth/hodge2026).
---

# Frontier math steering skill

Activate this skill when exploring open conjectures, designing algebraic or geometric algorithms, falsifying candidate constructions, or formalizing proofs in `hodge2026`.

## 1. Keep briefs short and non-overdetermined (`< 400` words)

1. Give the exact mathematical target, the executable `0/1` verifier command (`python3 -B verifiers/run_all.py` or a track evaluator under `challenges/`), and one clear search posture.
2. Never feed a frontier model a 1,500-word step-by-step recipe or a long list of banned ideas. Over-specified prompts trap reasoning models in local verification loops around the coordinator's framing instead of finding degree-of-freedom escapes.
3. Point local file-reading agents to 1 or 2 exact paths on disk rather than pasting 50 KB of source code into Turn 1.

## 2. Separate fast numerical falsification from Lean 4 formalization

1. **Toy witness first:** Before writing Lean 4, test candidate identities, syzygies, or cycle constructions in fast Python or C++20 on concrete finite-field or small-parameter fixtures against both positive controls and random null controls.
2. **Formalize after survival:** Turn on Lean 4 only after a structural identity or bounded obstruction survives numerical falsification across multiple primes or parameter points.

## 3. Use amnesic waves to prevent coordinate lock-in

1. Long single-thread agent sessions keep high token recall well past 500k tokens, which means early bad coordinate choices survive every summary and restart (see *Amnesic Orchestration*, [arXiv:2612.29781](https://arxiv.org/abs/2612.29781)).
2. Between exploration waves (roughly 80k to 120k tokens), wipe conversational prose and carry forward only verified code, machine-checked theorems, and exact-scope falsified claims.
3. When running parallel agents, keep at least `25%` to `50%` of slots in a clean-slate `amnesia` regime that sees only the problem statement and executable verifier.
4. **When NOT to reset:** If an active thread is still running >= 90% concrete tool experiments and making measurable bridge progress without repeating scripts, let it keep drilling vertically while launching any lateral category jump in a separate clean-slate sibling session.
5. **Stop survey tourism:** Do not hop to a new disconnected script topic every turn. Iterate vertically (`v1 -> v2 -> v3 -> v4`) on one concrete mathematical object, diagnose the exact step where degrees of freedom run short, and lift into a larger category where the missing operation exists natively.

## 4. Evolve search geometry across six axes

When an approach stalls, mutate the search geometry rather than tweaking surface wording:

- **Horizon patience:** Allow 4 to 5 iterations of bridge runway when intermediate invariants (such as Jacobian span, `Ext^2` rank drop, or jet order) advance before the final target closes.
- **Detour distance:** Escalate from `local` parameter edits to `foreign_category` bridges (Clifford spin modules, Macaulay Gorenstein colon linkage, `p`-adic Gross-Koblitz / Frobenius filters) and `growing_rank_tower` constructions (`r = 4 -> 8 -> 12 -> 16+` matrix factorizations or two-term derived complexes `E (+) F[1]`).
- **Memory regime:** Mix `amnesia` (clean slate), `positive_building_blocks` (verified lemmas only), and `resurrection_audit` (re-opening branches that were closed only at fixed `O(1)` rank or 1-step linear approximations).
- **Stance:** Rotate `propose`, `reframe-representation`, `interpolate-definition` (isolating the minimal intermediate invariant when several constructions hit the same degree ceiling), and cold cross-model `falsify`.

## 5. Run a four-point pre-proposal kill screen silently

Before proposing or implementing any candidate mechanism, try to break it on paper first:

1. **Degrees of freedom vs constraints:** Count independent equations against free parameters (subtracting gauge and automorphism equivalences). Fixed `O(1)` vector-bundle rank or single rank-4 Koszul factorizations fail at high codimension-2 charge whenever `Ext^2` or degree-12 residue dimensions exceed free parameters.
2. **Target coupling:** Verify that any proposed algebraic filter, sketch, or invariant couples directly to the target class `P(gamma)` or `Xi` rather than measuring target-blind marginal geometry.
3. **Matrix rank vs multi-step complexity:** Never equate full `Q`-rank or `F_p`-rank of an indicator or catalecticant matrix with impossibility. The identity matrix `I_N` has full rank `N`, and full middle catalecticant rank `[6, 21, 56]` still admits symmetrized inverse quadric nets and Galois-descended matrix factorizations. Full rank rules out 1-step low-rank factorization only.
4. **Exact-scope negative reporting (zero premature "Wall" claims):** Never confuse `X <= SAT` with a hardness lower bound, and never wrap a narrow negative result into a sweeping impossibility claim. State only the exact representation class ruled out (for example, slope-semistable rank-8 bundles or separately moving subtori) and name the concrete structure left open.

## 6. Cold cross-model falsification and `<= 250`-LOC zero-axiom Lean 4

1. Before promoting a nontrivial claim, run one cold adversarial falsification pass (ideally on a second model family) checking small primes, boundary degenerations, orientation signs, and scaling across three size rungs.
2. Keep every Lean 4 file in `lean_bundle/` human-navigable (`<= 250` active non-comment lines), zero `import` statements (or locked to the project manifest), zero programmatic `decide` table dumps, zero `sorry`, and a strictly empty `#print axioms` footprint `[]`.
