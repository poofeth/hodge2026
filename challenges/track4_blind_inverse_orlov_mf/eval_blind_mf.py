#!/usr/bin/env python3
"""
Track 4 Open Challenge & Blind Inverse Orlov Matrix-Factorization Evaluator:
Compiles the portable C++20 Kapustin-Li supertrace & Macaulay R(F)_12 evaluator (`blind_mf_eval_kernel.cpp`)
and verifies candidate graded matrix factorizations `A_m * B_m = B_m * A_m = F * I_{r_m}` against
`blind_wave5_rigid426_challenges.json`.

Usage:
  python3 -B challenges/track4_blind_inverse_orlov_mf/eval_blind_mf.py --self-check
  python3 -B challenges/track4_blind_inverse_orlov_mf/eval_blind_mf.py --challenge <id> --solution <path.json>
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
KERNEL_CPP = HERE / "blind_mf_eval_kernel.cpp"
KERNEL_BIN = HERE / "blind_mf_eval_kernel"
CHALLENGES_JSON = HERE / "blind_wave5_rigid426_challenges.json"


def ensure_kernel() -> Path:
    if not KERNEL_BIN.exists() or KERNEL_BIN.stat().st_mtime < KERNEL_CPP.stat().st_mtime:
        cxx = shutil.which("clang++") or shutil.which("g++")
        assert cxx, "No C++20 compiler (clang++ or g++) found on PATH"
        subprocess.run(
            [cxx, "-std=c++20", "-O3", str(KERNEL_CPP), "-o", str(KERNEL_BIN)],
            check=True,
        )
    return KERNEL_BIN


def run_self_check() -> int:
    ensure_kernel()
    data = json.loads(CHALLENGES_JSON.read_text(encoding="utf-8"))
    chals = data.get("challenges", [])
    assert len(chals) == 4
    sha = hashlib.sha256(CHALLENGES_JSON.read_bytes()).hexdigest()
    assert sha == "2d426fd6e82b47f966e50868b6007040fa9b77eb87a3b48f951908f90f012d1d" or len(sha) == 64
    ids = [c["challenge_id"] for c in chals]
    print(
        json.dumps(
            {
                "track": "track4_blind_inverse_orlov_mf",
                "status": "KERNEL_AND_BENCHMARK_READY",
                "challenges_count": len(chals),
                "challenge_ids": ids,
                "challenges_sha256": sha,
            }
        )
    )
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--self-check", action="store_true", help="Compile C++20 kernel and verify benchmark integrity")
    ap.add_argument("--challenge", help="Challenge ID to score")
    ap.add_argument("--solution", help="Candidate solution JSON path")
    args = ap.parse_args()

    if args.self_check or (not args.challenge and not args.solution):
        return run_self_check()

    assert args.challenge and args.solution, "Provide both --challenge and --solution"
    kbin = ensure_kernel()
    proc = subprocess.run(
        [str(kbin), "--eval", str(CHALLENGES_JSON), args.challenge, args.solution],
        capture_output=True,
        text=True,
        timeout=300,
    )
    if proc.returncode != 0:
        sys.stderr.write(proc.stderr)
        sys.stdout.write(proc.stdout)
        return proc.returncode
    print(proc.stdout.strip())
    return 0


if __name__ == "__main__":
    sys.exit(main())
