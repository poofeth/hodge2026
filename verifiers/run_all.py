#!/usr/bin/env python3
"""
One-command verification runner for `poofeth/hodge2026`:
  1. Audits all 100 zero-import Lean 4.37.1 modules in `lean_bundle/` for zero imports,
     <= 250 active non-comment LOC, and strictly empty axiom footprint `[]`.
  2. Runs all four open collaborative Hodge Conjecture challenge baseline verifiers
     (Track 1 Spin(2,7) & K3, Track 2 Non-Split Eightfold, Track 3 Long's Curve 983/151,
      and Track 4 C++20 Blind Inverse Orlov Matrix-Factorization Evaluator).
"""
from __future__ import annotations

from pathlib import Path
import subprocess
import sys
import time

REPO_ROOT = Path(__file__).resolve().parent.parent

CHECKS = [
    ("Zero-Import Zero-Axiom Lean 4.37.1 Suite (101+ Modules)", REPO_ROOT / "verifiers" / "verify_lean_zero_axioms.py", []),
    ("Track 1: Spin(2,7) Quartic Class Xi & Two-Surface Clifford K3 Bridge", REPO_ROOT / "challenges" / "track1_spin27_clifford_and_gfga" / "eval_track1_spin27.py", []),
    ("Track 2: Non-Split Quartic-CM Eightfold 17-Adic & Moment Closure", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "eval_track2_eightfold.py", []),
    ("Track 3: Long's Sextic Fourfold 983 Smooth CIs & 151 Global Liaison", REPO_ROOT / "challenges" / "track3_long_global151_smooth_liaison" / "eval_track3_long_liaison.py", []),
    ("Track 4: C++20 Blind Inverse Orlov Matrix-Factorization Kernel", REPO_ROOT / "challenges" / "track4_blind_inverse_orlov_mf" / "eval_blind_mf.py", ["--self-check"]),
    ("Track 5: Characteristic-0 Level-4 Dwork Sextic Pencil & Monic Fano Covers", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "eval_track5_dwork_level4.py", []),
    ("Track 5b: Dwork Order-12 Griffiths Tower, Gauss-Manin sqrt(1-psi^6) & Transposition Quotients", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "verify_dwork_census.py", []),
    ("Track 5c: Special-Fiber Characteristic-0 (2,4) Matrix Factorizations on Dwork Sextic Fourfolds", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "verify_special_fibre_mf.py", []),
    ("Track 5d: Generic-Psi Rank-6 (2,4) Determinantal Matrix Factorizations on Every Dwork Fiber (450/1170)", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "verify_generic_fibre_mf.py", []),
    ("Track 6: Rank-8 NL Divisor Semiregularity, Sparse S_9 Sp_8 Flags & Track 2 Norm Closure", REPO_ROOT / "challenges" / "track6_nl_divisor_and_sparse_s9_sp8" / "eval_track6_nl_and_sp8.py", []),
    ("Community Agent Grind Scoreboard (Queues A, B, C)", REPO_ROOT / "challenges" / "community_agent_grind" / "eval_community_grind.py", []),
]


def main() -> int:
    t0 = time.time()
    for label, script, extra in CHECKS:
        st = time.time()
        print(f"=== {label} ===", flush=True)
        proc = subprocess.run(
            [sys.executable, "-B", str(script)] + extra,
            cwd=str(REPO_ROOT),
            text=True,
        )
        if proc.returncode != 0:
            print(f"FAILED: {label}", file=sys.stderr)
            return proc.returncode
        print(f"  [OK in {time.time() - st:.2f}s]", flush=True)
    print(f"\nALL_HODGE2026_CHECKS_PASSED total_elapsed_s={time.time() - t0:.2f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
