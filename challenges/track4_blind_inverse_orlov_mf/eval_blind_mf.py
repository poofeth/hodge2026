#!/usr/bin/env python3
"""
Track 4 Open Challenge & Blind Inverse Orlov Matrix-Factorization Evaluator:
Compiles the portable C++20 Kapustin-Li supertrace & Macaulay R(F)_12 evaluator (`blind_mf_eval_kernel.cpp`)
and verifies candidate graded matrix factorizations `A_m * B_m = B_m * A_m = F * I_{r_m}` against
`blind_wave5_rigid426_challenges.json`.

Self-check (`--self-check`) runs:
  1. Strict SHA-256 verification of `blind_wave5_rigid426_challenges.json`.
  2. One live positive-control 4x4 Koszul matrix factorization on a smooth sextic fourfold over F_31337.
  3. Three planted negative-control submissions (corrupted A*B != F*I_4, wrong target class P_target,
     and cancelling zero-supertrace two-block witness), asserting the C++20 kernel rejects all three.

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
import tempfile

HERE = Path(__file__).resolve().parent
KERNEL_CPP = HERE / "blind_mf_eval_kernel.cpp"
KERNEL_BIN = HERE / "blind_mf_eval_kernel"
CHALLENGES_JSON = HERE / "blind_wave5_rigid426_challenges.json"
EXPECTED_CHALLENGES_SHA256 = "322cbb108905ee42a90ee157bed181f6b5ffd9bf5121cf6a8ad53afbbfc0a5a6"


def ensure_kernel() -> Path:
    if not KERNEL_BIN.exists() or KERNEL_BIN.stat().st_mtime < KERNEL_CPP.stat().st_mtime:
        cxx = shutil.which("clang++") or shutil.which("g++")
        assert cxx, "No C++20 compiler (clang++ or g++) found on PATH"
        subprocess.run(
            [cxx, "-std=c++20", "-O3", str(KERNEL_CPP), "-o", str(KERNEL_BIN)],
            check=True,
        )
    return KERNEL_BIN


def poly_neg(poly: list[list[int]], p: int) -> list[list[int]]:
    return [m[:6] + [(-m[6]) % p] for m in poly if m[6] % p != 0]


def build_koszul_4x4(u: list[list[list[int]]], v: list[list[list[int]]], p: int) -> tuple[list, list]:
    """Standard 4x4 Koszul matrix factorization A * B = B * A = (u0*v0 + u1*v1 + u2*v2) * I_4.
    Basis of Lambda^even: (1, e12, e13, e23); Lambda^odd: (e1, e2, e3, e123).
    """
    u0, u1, u2 = u
    v0, v1, v2 = v
    A = [
        [v0, v1, v2, []],
        [poly_neg(u1, p), u0, [], v2],
        [poly_neg(u2, p), [], u0, poly_neg(v1, p)],
        [[], poly_neg(u2, p), u1, v0],
    ]
    B = [
        [u0, poly_neg(v1, p), poly_neg(v2, p), []],
        [u1, v0, [], poly_neg(v2, p)],
        [u2, [], v0, v1],
        [[], u2, poly_neg(u1, p), u0],
    ]
    return A, B


def run_control_tests(kbin: Path) -> dict:
    """Execute 1 positive control and 3 planted negative controls through the C++20 kernel."""
    p = 31337
    # Smooth sextic F = x0*(x0^5 + x3^5) + x1*(x1^5 + x4^5) + x2*(x2^5 + x5^5)
    # Wait: x0^6 + x0*x3^5 + ... is singular at [0:0:0:1:0:0]? Check: dF/dx0 = 6 x0^5 + x3^5 != 0 at x3=1!
    # Even simpler smooth Fermat-type split: F = x0*x0^5 + x3*x3^5 + ... -> group into 3 pairs:
    # u0 = x0 + x3, v0 = x0^5 - x0^4 x3 + x0^3 x3^2 - x0^2 x3^3 + x0 x3^4 - x3^5? No: (x0 + x3)(x0^5 - ... + x3^5) = x0^6 + x3^6!
    u = []
    v = []
    F_mons = []
    for i in range(3):
        j = i + 3
        ui = [[1 if k == i else 0 for k in range(6)] + [1], [1 if k == j else 0 for k in range(6)] + [1]]
        vi = []
        for a in range(6):
            b = 5 - a
            # (x + y) * (x^5 - x^4 y + x^3 y^2 - x^2 y^3 + x y^4 - y^5) = x^6 - y^6 (a=5 has coeff +1)
            c = 1 if (a % 2 == 1) else (p - 1)
            mon = [0] * 6
            mon[i] = a
            mon[j] = b
            vi.append(mon + [c])
        u.append(ui)
        v.append(vi)
        # x_i^6 - x_j^6:
        mi = [0] * 6
        mj = [0] * 6
        mi[i] = 6
        mj[j] = 6
        F_mons.append(mi + [1])
        F_mons.append(mj + [p - 1])

    A, B = build_koszul_4x4(u, v, p)
    pos_sol = {"blocks": [{"weight": 1, "rank": 4, "A": A, "B": B}]}

    with tempfile.TemporaryDirectory() as tmp:
        tdir = Path(tmp)
        inp_json = tdir / "inp_ctrl.json"
        sol_pos = tdir / "sol_pos.json"
        inp_json.write_text(json.dumps({"F_monomials": F_mons, "blocks": pos_sol["blocks"]}), encoding="utf-8")
        sol_pos.write_text(json.dumps(pos_sol), encoding="utf-8")

        kl_proc = subprocess.run(
            [str(kbin), "--compute-kl", str(p), str(inp_json)],
            capture_output=True,
            text=True,
            timeout=120,
        )
        assert kl_proc.returncode == 0, f"Positive control --compute-kl failed: {kl_proc.stdout} {kl_proc.stderr}"
        kl_res = json.loads(kl_proc.stdout)
        assert kl_res["smooth"] is True and kl_res["dim_R12"] == 1751 and kl_res["nonzero_canonical_monomials"] > 0

        chal_obj = {
            "challenges": [
                {
                    "challenge_id": "selfcheck_pos",
                    "p": p,
                    "F_monomials": F_mons,
                    "P_target_monomials": kl_res["P_canonical_monomials"],
                },
                {
                    "challenge_id": "selfcheck_wrong_target",
                    "p": p,
                    "F_monomials": F_mons,
                    "P_target_monomials": [[2, 2, 2, 2, 2, 2, 1]],
                },
            ]
        }
        c_path = tdir / "ctrl_chals.json"
        c_path.write_text(json.dumps(chal_obj), encoding="utf-8")

        # 1. Positive control must PASS with 0 mismatches
        ev_pos = subprocess.run(
            [str(kbin), "--eval", str(c_path), "selfcheck_pos", str(sol_pos)],
            capture_output=True,
            text=True,
            timeout=120,
        )
        assert ev_pos.returncode == 0, f"Positive control --eval failed: {ev_pos.stdout}"
        ev_pos_json = json.loads(ev_pos.stdout)
        assert ev_pos_json.get("status") == "PASS" and ev_pos_json.get("r12_mismatches") == 0

        # 2. Negative control A: corrupted entry in A (A*B != F*I_4) must FAIL
        A_bad = json.loads(json.dumps(A))
        A_bad[0][0][0][6] = (A_bad[0][0][0][6] + 1) % p
        sol_bad_ab = tdir / "sol_bad_ab.json"
        sol_bad_ab.write_text(json.dumps({"blocks": [{"weight": 1, "rank": 4, "A": A_bad, "B": B}]}), encoding="utf-8")
        ev_neg1 = subprocess.run([str(kbin), "--eval", str(c_path), "selfcheck_pos", str(sol_bad_ab)], capture_output=True, text=True)
        assert ev_neg1.returncode != 0 or json.loads(ev_neg1.stdout).get("status") != "PASS"

        # 3. Negative control B: valid MF evaluated against wrong target class must FAIL
        ev_neg2 = subprocess.run([str(kbin), "--eval", str(c_path), "selfcheck_wrong_target", str(sol_pos)], capture_output=True, text=True)
        assert ev_neg2.returncode != 0 or json.loads(ev_neg2.stdout).get("status") != "PASS"

        # 4. Negative control C: cancelling (+1, -1) blocks with zero net supertrace must FAIL
        sol_zero = tdir / "sol_zero.json"
        sol_zero.write_text(
            json.dumps(
                {
                    "blocks": [
                        {"weight": 1, "rank": 4, "A": A, "B": B},
                        {"weight": p - 1, "rank": 4, "A": A, "B": B},
                    ]
                }
            ),
            encoding="utf-8",
        )
        ev_neg3 = subprocess.run([str(kbin), "--eval", str(c_path), "selfcheck_pos", str(sol_zero)], capture_output=True, text=True)
        assert ev_neg3.returncode != 0 or json.loads(ev_neg3.stdout).get("status") != "PASS"

    return {"positive_controls_passed": 1, "negative_controls_rejected": 3}


def run_self_check() -> int:
    kbin = ensure_kernel()
    data = json.loads(CHALLENGES_JSON.read_text(encoding="utf-8"))
    chals = data.get("challenges", [])
    assert len(chals) == 4
    sha = hashlib.sha256(CHALLENGES_JSON.read_bytes()).hexdigest()
    assert sha == EXPECTED_CHALLENGES_SHA256, f"SHA-256 mismatch: expected {EXPECTED_CHALLENGES_SHA256}, got {sha}"
    ctrl = run_control_tests(kbin)
    ids = [c["challenge_id"] for c in chals]
    print(
        json.dumps(
            {
                "track": "track4_blind_inverse_orlov_mf",
                "status": "KERNEL_BENCHMARK_AND_CONTROLS_VERIFIED",
                "challenges_count": len(chals),
                "challenge_ids": ids,
                "challenges_sha256": sha,
                **ctrl,
            }
        )
    )
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--self-check", action="store_true", help="Compile C++20 kernel and verify benchmark + positive/negative controls")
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
