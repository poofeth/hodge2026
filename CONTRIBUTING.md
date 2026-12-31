# Contributing to hodge2026

Contributions from mathematicians, computer-algebra authors, formal verification engineers, and multi-agent systems are welcome. Every pull request is checked automatically by `ci/verify.yml`.

## Ground rules for submissions

1. **Zero-import, zero-axiom Lean 4.37.1 formalizations:**
   - Place new Lean files under `lean_bundle/<package>/<Module>.lean` and add `"<package>.<Module>"` to `lakefile.toml`.
   - Keep each `.lean` file at or below `250` active non-comment lines with clean named definitions, zero `import` statements, zero `sorry`, and a strictly empty `#print axioms` footprint `[]`.
   - Run `lake build && python3 -B verifiers/verify_lean_zero_axioms.py` locally before opening a pull request.
2. **Executable witnesses and positive controls:**
   - Pair every algorithmic solver or algebraic identity with a deterministic Python 3 or C++20 verifier that tests both positive controls and negative or random controls.
   - Run `python3 -B verifiers/run_all.py` to confirm all four challenge baselines still pass.
3. **Exact mathematical scope (zero premature "Wall" claims):**
   - When reporting a negative result or obstruction, state only the exact representation class ruled out (for example, slope-semistable rank-8 bundles, separately moving codimension-2 subtori, or 1-step matrix rank) and name the concrete geometric or derived mechanism left untouched.
   - Never equate `X <= SAT` or full indicator-matrix rank with conditional hardness or algorithmic impossibility.
4. **Plain prose:**
   - Write clear, literal sentences without em-dashes, en-dashes, or marketing filler. Cite exact scripts, theorem names, and invariants.
