#!/usr/bin/env python3
"""
Community Agent Grind Verifier & Live Scoreboard for poofeth/hodge2026:
Three standalone, zero-collision work queues designed for external contributor agents
(Claude Code, Codex, Gemini CLI / Antigravity, Cursor) that do NOT overlap our active threads:

  Queue A (Lean 4 Micro-Theorems C01..C10):
    Self-contained zero-import, zero-axiom Lean 4.37.1 files (<= 250 active LOC, < 2s compile,
    zero Mathlib download) placed in `lean_bundle/Hodge2026_Community_C<NN>_*.lean`.

  Queue B (Sp_16 Rank-136 Multi-Splitting Parabolic Open-Orbit Atlas):
    Balanced 3-fiber triples (a, b, c) with dim_Sp16(a) + dim_Sp16(b) + dim_GL16(c) == 136
    achieving full evaluation rank 136 / 136 simultaneously across four Harder-Narasimhan
    symplectic bundle splittings on P^1 (`even_0`, `odd_1`, `even_11`, `even_2`) over two primes.

  Queue C (Progressive Non-Dwork & Blind Sextic Matrix-Factorization Ladder):
    3 smooth non-Dwork warm-up challenges (`warmup_nd1..nd3`) + 4 open blind rungs (`w5_rung1..4`)
    scored by the portable C++20 Kapustin-Li supertrace kernel (`blind_mf_eval_kernel.cpp`).

Usage:
  python3 -B challenges/community_agent_grind/eval_community_grind.py
  python3 -B challenges/community_agent_grind/eval_community_grind.py --verify-sp16 path/to/triples.json
  python3 -B challenges/community_agent_grind/eval_community_grind.py --verify-mf <challenge_id> path/to/witness.json
"""
from __future__ import annotations

import argparse
import json
from math import comb
from pathlib import Path
import random
import re
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
LEAN_DIR = REPO_ROOT / "lean_bundle"
SUBMISSIONS_DIR = HERE / "submissions"
WARMUP_JSON = HERE / "warmup_non_dwork_sextics.json"
TRACK4_DIR = REPO_ROOT / "challenges" / "track4_blind_inverse_orlov_mf"
TRACK4_JSON = TRACK4_DIR / "blind_wave5_rigid426_challenges.json"

QUEUE_A_IDS = [f"C{i:02d}" for i in range(1, 11)]

SP16_SPLITTINGS: dict[str, list[int]] = {
    "even_0": [0] * 16,
    "odd_1": [1] + [0] * 14 + [-1],
    "even_11": [1, 1] + [0] * 12 + [-1, -1],
    "even_2": [2] + [0] * 14 + [-2],
}


def find_lean_bin() -> str | None:
    cand = shutil.which("lean")
    if cand:
        return cand
    home_lean = Path.home() / ".elan" / "bin" / "lean"
    if home_lean.exists():
        return str(home_lean)
    return None


def sp_flag_dim(steps: tuple[int, ...], n: int = 8) -> int:
    if any(k < 1 or k > n for k in steps) or list(steps) != sorted(set(steps)):
        raise ValueError(f"Invalid Sp_{2*n} isotropic flag steps (must be strictly increasing in 1..{n}): {steps}")
    return sum((a - b) * (2 * n - a - b) - comb(a - b, 2) for a, b in zip(steps, (0,) + steps))


def gl_flag_dim(steps: tuple[int, ...], m: int = 16) -> int:
    if any(k < 1 or k >= m for k in steps) or list(steps) != sorted(set(steps)):
        raise ValueError(f"Invalid GL_{m} flag steps (must be strictly increasing in 1..{m-1}): {steps}")
    return sum((a - b) * (m - a) for a, b in zip(steps, (0,) + steps))


def rank_mod_p(rows: list[list[int]], ncols: int, p: int) -> int:
    if not rows:
        return 0
    mat = [[x % p for x in r] for r in rows]
    m = len(mat)
    rk = 0
    for col in range(ncols):
        piv = next((r for r in range(rk, m) if mat[r][col] != 0), None)
        if piv is None:
            continue
        mat[rk], mat[piv] = mat[piv], mat[rk]
        inv = pow(mat[rk][col], p - 2, p)
        piv_row = [(v * inv) % p for v in mat[rk]]
        mat[rk] = piv_row
        for r in range(rk + 1, m):
            f = mat[r][col]
            if f:
                mr = mat[r]
                for c in range(col, ncols):
                    mr[c] = (mr[c] - f * piv_row[c]) % p
        rk += 1
    return rk


def sp16_splitting_sections_at_three_fibers(degs: list[int], p: int) -> list[list[list[list[int]]]]:
    """
    Build exact basis of H^0(P^1, sp(E)) evaluated at the three marked fibers:
      fiber 0: (u, v) = (1, 0) [z = 0]
      fiber 1: (u, v) = (0, 1) [z = infinity]
      fiber 2: (u, v) = (1, 1) [z = 1]
    Symplectic form J on Q^16 has J[r, 15 - r] = +1 for r < 8 and -1 for r >= 8,
    pairing O(degs[r]) with O(degs[15 - r]) = O(-degs[r]).
    For each 0 <= k <= l < 16 with delta = -degs[k] - degs[l] >= 0 and each 0 <= t <= delta,
    monomial m(u, v) = u^t v^{delta - t} gives a global section X(u, v) in H^0(P^1, sp(E))
    via X_{15 - l, k} = s_l * m(u, v) and X_{15 - k, l} = s_k * m(u, v), where s_r = +1 (r < 8) else -1.
    """
    pts = [(1, 0), (0, 1), (1, 1)]
    fibers: list[list[list[list[int]]]] = [[], [], []]
    for k in range(16):
        sk = 1 if k < 8 else -1
        rk = 15 - k
        for l in range(k, 16):
            delta = -degs[k] - degs[l]
            if delta < 0:
                continue
            sl = 1 if l < 8 else -1
            rl = 15 - l
            for t in range(delta + 1):
                for f_idx, (u, v) in enumerate(pts):
                    val = ((u ** t) * (v ** (delta - t))) % p
                    M = [[0] * 16 for _ in range(16)]
                    if val:
                        M[rl][k] = (M[rl][k] + sl * val) % p
                        if l != k:
                            M[rk][l] = (M[rk][l] + sk * val) % p
                    fibers[f_idx].append(M)
    return fibers


def sp16_random_frames(p: int, seed: int) -> list[tuple[list[list[int]], list[list[int]]]]:
    """Generate two random Sp_16(F_p) frames (G, G^{-1}) and one random GL_16(F_p) frame (R, R^{-1})."""
    rng = random.Random(seed)
    J = [[0] * 16 for _ in range(16)]
    for i in range(16):
        J[i][15 - i] = 1 if i < 8 else p - 1

    def mm(A: list[list[int]], B: list[list[int]]) -> list[list[int]]:
        out = [[0] * 16 for _ in range(16)]
        for i in range(16):
            ai = A[i]
            oi = out[i]
            for k in range(16):
                aik = ai[k]
                if aik:
                    bk = B[k]
                    for j in range(16):
                        oi[j] = (oi[j] + aik * bk[j]) % p
        return out

    def rand_sp16() -> tuple[list[list[int]], list[list[int]]]:
        L = [[1 if i == j else 0 for j in range(16)] for i in range(16)]
        for _ in range(36):
            v = [rng.randrange(p) for _ in range(16)]
            # Symplectic transvection L <- (I + v (v^T J)) * L:
            vJ = [(v[15 - c] * (1 if (15 - c) < 8 else p - 1)) % p for c in range(16)]
            w = [sum(vJ[k] * L[k][j] for k in range(16)) % p for j in range(16)]
            for i in range(16):
                vi = v[i]
                if vi:
                    li = L[i]
                    for j in range(16):
                        li[j] = (li[j] + vi * w[j]) % p
        # L^{-1} = -J L^T J:
        LT = [[L[j][i] for j in range(16)] for i in range(16)]
        negJ = [[(p - J[i][j]) % p for j in range(16)] for i in range(16)]
        Linv = mm(mm(negJ, LT), J)
        return L, Linv

    def rand_gl16() -> tuple[list[list[int]], list[list[int]]]:
        while True:
            R = [[rng.randrange(p) for _ in range(16)] for _ in range(16)]
            aug = [R[i][:] + [1 if i == j else 0 for j in range(16)] for i in range(16)]
            ok = True
            for col in range(16):
                piv = next((r for r in range(col, 16) if aug[r][col] != 0), None)
                if piv is None:
                    ok = False
                    break
                aug[col], aug[piv] = aug[piv], aug[col]
                inv = pow(aug[col][col], p - 2, p)
                aug[col] = [(x * inv) % p for x in aug[col]]
                for r in range(16):
                    if r != col and aug[r][col] != 0:
                        f = aug[r][col]
                        aug[r] = [(aug[r][c] - f * aug[col][c]) % p for c in range(32)]
            if ok:
                Rinv = [row[16:] for row in aug]
                return R, Rinv

    return [rand_sp16(), rand_sp16(), rand_gl16()]


def evaluate_sp16_triple(
    a: tuple[int, ...],
    b: tuple[int, ...],
    c: tuple[int, ...],
    primes_seeds: list[tuple[int, int]] | None = None,
) -> dict:
    if primes_seeds is None:
        primes_seeds = [(10007, 20261231), (65521, 9918273)]
    da, db, dc = sp_flag_dim(a, 8), sp_flag_dim(b, 8), gl_flag_dim(c, 16)
    dim_sum = da + db + dc
    if dim_sum != 136:
        raise ValueError(f"Triple {(a, b, c)} is not balanced: {da} + {db} + {dc} = {dim_sum} != 136")

    ranks: dict[str, list[int]] = {k: [] for k in SP16_SPLITTINGS}
    for p, seed in primes_seeds:
        frames = sp16_random_frames(p, seed)
        for s_name, degs in SP16_SPLITTINGS.items():
            fib_sections = sp16_splitting_sections_at_three_fibers(degs, p)
            nsec = len(fib_sections[0])
            eqs: list[list[int]] = []
            for fib_idx, steps in enumerate((a, b, c)):
                if not steps:
                    continue
                U, V = frames[fib_idx]
                # Conjugate each section M -> V * M * U in the chosen flag frame,
                # so preserving standard prefix subspace W_t forces lower-left block [t:, :t] == 0:
                conj_mats = []
                for M in fib_sections[fib_idx]:
                    MU = [[0] * 16 for _ in range(16)]
                    for i in range(16):
                        mi = M[i]
                        for k in range(16):
                            mik = mi[k]
                            if mik:
                                uk = U[k]
                                mui = MU[i]
                                for j in range(16):
                                    mui[j] = (mui[j] + mik * uk[j]) % p
                    VMU = [[0] * 16 for _ in range(16)]
                    for i in range(16):
                        vi = V[i]
                        vmui = VMU[i]
                        for k in range(16):
                            vik = vi[k]
                            if vik:
                                muk = MU[k]
                                for j in range(16):
                                    vmui[j] = (vmui[j] + vik * muk[j]) % p
                    conj_mats.append(VMU)
                for t in steps:
                    for r in range(t, 16):
                        for col in range(t):
                            eqs.append([cm[r][col] for cm in conj_mats])
            ranks[s_name].append(rank_mod_p(eqs, nsec, p))

    all_136 = all(max(v) == 136 and min(v) == 136 for v in ranks.values())
    return {
        "triple": [list(a), list(b), list(c)],
        "dims": [da, db, dc],
        "total_flag_steps": len(a) + len(b) + len(c),
        "ranks_by_splitting": ranks,
        "full_open_orbit_all_4_splittings": all_136,
    }


def audit_queue_a_lean() -> dict:
    lean_bin = find_lean_bin()
    verified = []
    errors = {}
    for cid in QUEUE_A_IDS:
        matches = sorted(LEAN_DIR.glob(f"Hodge2026_Community_{cid}_*.lean"))
        if not matches:
            continue
        f = matches[0]
        src = f.read_text(encoding="utf-8")
        # Strip comments for active LOC and banned-token scan:
        clean = re.sub(r"/-.*?-/", "", src, flags=re.S)
        active_lines = [ln for ln in (ln.split("--")[0].strip() for ln in clean.splitlines()) if ln]
        if any(ln.startswith("import ") for ln in active_lines):
            errors[cid] = f"{f.name}: imports are forbidden in zero-import lean_bundle"
            continue
        if len(active_lines) > 250:
            errors[cid] = f"{f.name}: {len(active_lines)} active LOC exceeds 250 limit"
            continue
        if re.search(r"\b(sorry|axiom|admit|unsafe)\b", clean):
            errors[cid] = f"{f.name}: forbidden token (sorry/axiom/admit/unsafe)"
            continue
        if lean_bin:
            proc = subprocess.run([lean_bin, str(f)], capture_output=True, text=True, timeout=30)
            if proc.returncode != 0:
                errors[cid] = f"{f.name}: lean compile failed: {proc.stdout} {proc.stderr}".strip()
                continue
        verified.append({"id": cid, "file": f.name, "active_loc": len(active_lines)})
    return {
        "claimed_and_verified": len(verified),
        "total_slots": len(QUEUE_A_IDS),
        "open_ids": [cid for cid in QUEUE_A_IDS if cid not in {v["id"] for v in verified}],
        "verified_files": verified,
        "errors": errors,
    }


def ensure_mf_kernel() -> Path:
    subprocess.run(["python3", "-B", str(TRACK4_DIR / "eval_blind_mf.py"), "--self-check"], check=True, stdout=subprocess.DEVNULL)
    return TRACK4_DIR / "blind_mf_eval_kernel"


def verify_mf_submission(cid: str, sol_path: Path) -> dict:
    kbin = ensure_mf_kernel()
    cjson = WARMUP_JSON if cid.startswith("warmup_") else TRACK4_JSON
    proc = subprocess.run([str(kbin), "--eval", str(cjson), cid, str(sol_path)], capture_output=True, text=True, timeout=300)
    out = json.loads(proc.stdout)
    if proc.returncode != 0 or out.get("status") != "PASS":
        raise RuntimeError(f"MF verification failed for {cid}: {proc.stdout.strip()} {proc.stderr.strip()}")
    return out


def run_scoreboard_and_baseline() -> int:
    # 1. Queue A (Lean 4 micro-theorems C01..C10):
    qa = audit_queue_a_lean()
    if qa["errors"]:
        raise RuntimeError(f"Queue A Lean errors: {qa['errors']}")

    # 2. Queue B (Sp_16 Rank-136 Multi-Splitting Open-Orbit Atlas):
    # Verify baseline naive balanced failures: ((8,), (8,), (8,)) [36+36+64=136] drops below 136!
    naive_lagrangians = evaluate_sp16_triple((8,), (8,), (8,), [(10007, 20261231)])
    assert not naive_lagrangians["full_open_orbit_all_4_splittings"], "Expected ((8,),(8,),(8,)) to have hidden stabilizer!"
    assert naive_lagrangians["ranks_by_splitting"]["even_0"][0] < 136

    sp16_verified_triples = []
    for sub in sorted(SUBMISSIONS_DIR.glob("sp16_*.json")) if SUBMISSIONS_DIR.exists() else []:
        payload = json.loads(sub.read_text(encoding="utf-8"))
        for raw_t in payload.get("triples", []):
            a, b, c = tuple(raw_t[0]), tuple(raw_t[1]), tuple(raw_t[2])
            ev = evaluate_sp16_triple(a, b, c)
            if not ev["full_open_orbit_all_4_splittings"]:
                raise RuntimeError(f"Submission {sub.name} triple {raw_t} failed 136/136 check: {ev}")
            sp16_verified_triples.append(ev)

    # 3. Queue C (Warm-up + Blind Non-Dwork Sextic MF Ladder):
    warmup_ids = []
    if WARMUP_JSON.exists():
        wdata = json.loads(WARMUP_JSON.read_text(encoding="utf-8"))
        warmup_ids = [c["challenge_id"] for c in wdata.get("challenges", [])]
    blind_ids = [c["challenge_id"] for c in json.loads(TRACK4_JSON.read_text(encoding="utf-8")).get("challenges", [])]

    mf_solved = []
    for sub in sorted(SUBMISSIONS_DIR.glob("mf_*.json")) if SUBMISSIONS_DIR.exists() else []:
        cid = sub.stem[len("mf_"):]
        mf_solved.append(verify_mf_submission(cid, sub))

    summary = {
        "track": "community_agent_grind",
        "status": "SCOREBOARD_OK",
        "queue_a_zero_import_lean": {
            "verified": qa["claimed_and_verified"],
            "total": qa["total_slots"],
            "open_ids": qa["open_ids"],
        },
        "queue_b_sp16_multisplitting_atlas": {
            "naive_8_8_8_even0_rank": naive_lagrangians["ranks_by_splitting"]["even_0"][0],
            "target_rank": 136,
            "verified_full_rank_triples": len(sp16_verified_triples),
            "best_total_flag_steps": min((t["total_flag_steps"] for t in sp16_verified_triples), default=None),
        },
        "queue_c_non_dwork_and_blind_mf_ladder": {
            "warmup_challenges": warmup_ids,
            "open_blind_rungs": blind_ids,
            "verified_submissions": len(mf_solved),
        },
    }
    print(json.dumps(summary))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify-sp16", help="Verify a JSON file containing {'triples': [[[a...],[b...],[c...]], ...]}")
    ap.add_argument("--verify-mf", nargs=2, metavar=("CHALLENGE_ID", "WITNESS_JSON"), help="Verify a matrix-factorization witness JSON")
    args = ap.parse_args()

    if args.verify_sp16:
        payload = json.loads(Path(args.verify_sp16).read_text(encoding="utf-8"))
        results = [evaluate_sp16_triple(tuple(t[0]), tuple(t[1]), tuple(t[2])) for t in payload["triples"]]
        ok = all(r["full_open_orbit_all_4_splittings"] for r in results)
        print(json.dumps({"status": "PASS" if ok else "FAIL", "count": len(results), "results": results}, indent=2))
        return 0 if ok else 1

    if args.verify_mf:
        cid, wpath = args.verify_mf
        out = verify_mf_submission(cid, Path(wpath))
        print(json.dumps(out, indent=2))
        return 0

    return run_scoreboard_and_baseline()


if __name__ == "__main__":
    sys.exit(main())
