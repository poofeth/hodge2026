#!/usr/bin/env python3
"""verify_h4_asym_witness.py: Part 2(b) (H4.1) verifier for the asymmetric witness over F_251.

Positive checks (recomputed from data/h4_asym_p251_k8.json):
  W1  every block is a Weil restriction [[A_r, -A_i], [A_i, A_r]] of a 4 x 4 Koszul MF over F_{p^2}
      and satisfies A B = B A = F I_8 exactly;
  W2  each plane pair is genuinely non-rational: Pi != conj(Pi) (span of both is P^5) and F vanishes
      identically on Pi (checked at 40 random F_{p^2}-points of each plane);
  W3  the original track4 C++20 kernel (--eval) accepts the 8-block, rank-64 witness against P_target
      with 0 mismatches in R(F)_12;
  W4  catalecticant ranks [6, 21, 56];
  W5  Aut(F) = {1}: the F_p-rational certificate through the covariant operator M_F (recomputed);
  W6  F_2(F_p) = 0: exhaustive plane-free certificate (bin/plane_free);
  W7  stored Jacobian data: smooth (dim R_25 = 0) and rank H_P = 304 = 16 * 19 (hlab); the heavy
      replay receipt (original kernel --inspect) is checked if present.
Negative controls:
  N1  the Fermat sextic and a tau-symmetric sextic are NOT certified by the Aut certificate;
  N2  a sextic containing the F_p-plane {x3 = x4 = x5 = 0} is NOT certified plane-free;
  N3  a corrupted block entry breaks A B = F I_8;
  N4  the kernel rejects the witness against a wrong target class.
Honest scope: rank 304 < 426.  Fixed-cycle constructions obey rank <= h - 35 + s - e (h = conditions
imposed on sextics, s = stabilizer dimension, e = non-projective deformations), here 447 - 35 - 108.
"""
from __future__ import annotations

import hashlib
import json
import random
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "scripts"))
from hlib import (KERNEL, PLANE_FREE, check_mf, from_json_poly, pclean, peval, rank_mod, to_json_poly, rand_form)  # noqa: E402
from autlib import catalecticant, rho_matrices  # noqa: E402
from h4_asym import aut_certificate  # noqa: E402

RESULTS = []
T0 = time.time()


def check(name, cond, detail=""):
    RESULTS.append({"check": name, "pass": bool(cond), "detail": str(detail)[:400]})
    print(("PASS " if cond else "FAIL ") + name + " | " + str(detail)[:220], flush=True)
    return bool(cond)


def cpow(z, e, p):
    r = (1, 0)
    for _ in range(e):
        r = ((r[0] * z[0] - r[1] * z[1]) % p, (r[0] * z[1] + r[1] * z[0]) % p)
    return r


def ceval(F, x, p):
    s = (0, 0)
    for m, c in F.items():
        t = (c % p, 0)
        for xi, e in zip(x, m):
            if e:
                q = cpow(xi, e, p)
                t = ((t[0] * q[0] - t[1] * q[1]) % p, (t[0] * q[1] + t[1] * q[0]) % p)
        s = ((s[0] + t[0]) % p, (s[1] + t[1]) % p)
    return s


def kernel_eval(F_json, P_json, blocks, p):
    with tempfile.TemporaryDirectory() as td:
        cj = Path(td) / "c.json"
        sj = Path(td) / "s.json"
        cj.write_text(json.dumps({"challenges": [{"challenge_id": "h4", "p": p, "F_monomials": F_json, "P_target_monomials": P_json}]}))
        sj.write_text(json.dumps({"blocks": blocks}))
        out = subprocess.run([str(KERNEL), "--eval", str(cj), "h4", str(sj)], capture_output=True, text=True, timeout=280)
        try:
            return json.loads(out.stdout), out.returncode
        except Exception:
            return {"status": "FAIL", "raw": out.stdout[:200]}, out.returncode


def main():
    d = json.loads((HERE / "data" / "h4_asym_p251_k8.json").read_text())
    p = d["p"]
    F = from_json_poly(d["F"])
    rng = random.Random(5)
    # W1
    ok_all, weil_ok = True, True
    for b in d["blocks"]:
        A = [[from_json_poly(f) for f in r] for r in b["A"]]
        B = [[from_json_poly(f) for f in r] for r in b["B"]]
        ok_all &= check_mf(A, B, F, p)
        for M in (A, B):
            for i in range(4):
                for j in range(4):
                    weil_ok &= pclean(M[i][j], p) == pclean(M[4 + i][4 + j], p)
                    neg = {k: (-v) % p for k, v in M[4 + i][j].items()}
                    weil_ok &= pclean(M[i][4 + j], p) == pclean(neg, p)
    check("W1_eight_weil_restricted_blocks_are_MFs", ok_all and len(d["blocks"]) == 8 and all(b["rank"] == 8 for b in d["blocks"]), "A B = B A = F I_8")
    check("W1_weil_block_structure", weil_ok, "[[A_r, -A_i], [A_i, A_r]]")
    # W2
    nonrat, vanish = True, True
    span_ranks = []
    for pl in d["planes"]:
        Pr, Pi = pl["re"], pl["im"]
        rows = [list(r) for r in Pr] + [list(r) for r in Pi]
        rk = rank_mod(np.array(rows, dtype=np.int64), p)
        span_ranks.append(rk)
        nonrat &= rk > 3  # Pi != conj(Pi), so Pi is not F_p-rational
        for _ in range(40):
            y = [rng.randrange(p) for _ in range(3)]
            x = [((sum(y[k] * Pr[k][i] for k in range(3))) % p, (sum(y[k] * Pi[k][i] for k in range(3))) % p) for i in range(6)]
            vanish &= ceval(F, x, p) == (0, 0)
    check("W2_plane_pairs_non_rational_and_on_X", nonrat and vanish and sum(6 - r for r in span_ranks) == 448 - d["conditions_rank"],
          f"span ranks {span_ranks} (rank 5 = Pi meets conj(Pi) in one F_p-point, explaining 447 = 448 - 1 conditions); F|_Pi = 0")
    # W4
    cats = [int(rank_mod(catalecticant(F, a, p), p)) for a in (1, 2, 3)]
    check("W4_catalecticants_full", cats == [6, 21, 56], cats)
    # W5
    rho = rho_matrices(p)
    cert = aut_certificate(F, p, rho)
    check("W5_aut_trivial_certificate", cert["certified"] and cert["mu_M"] == d["aut_certificate"]["mu_M"],
          {k: cert.get(k) for k in ("mu_M", "trace_Y0_sq", "trace_Y0_cube", "nu", "F_q0", "factor_degrees_rest")})
    # N1
    fermat = {tuple(6 if k == i else 0 for k in range(6)): 1 for i in range(6)}
    cf = aut_certificate(fermat, p, rho)
    Fs = {m: c for m, c in rand_form(6, p, random.Random(9)).items() if m[5] % 2 == 0}
    cs = aut_certificate(Fs, p, rho)
    check("N1_symmetric_sextics_not_certified", (not cf["certified"]) and (not cs["certified"]), "Fermat and x5 -> -x5 invariant")
    # W6 / N2
    def plane_free(Fd):
        with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
            json.dump({"F_monomials": to_json_poly(Fd)}, fh)
            path = fh.name
        out = subprocess.run([str(PLANE_FREE), str(p), path], capture_output=True, text=True, timeout=250)
        return json.loads(out.stdout)
    pf = plane_free(F)
    check("W6_no_Fp_planes", pf["Fp_planes_certified_absent"] and pf["S0_points"] > 0, pf)
    Fpl = {m: c for m, c in rand_form(6, 31, random.Random(4)).items() if not (m[3] == 0 and m[4] == 0 and m[5] == 0)}
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
        json.dump({"F_monomials": to_json_poly(Fpl)}, fh)
        path = fh.name
    pfn = json.loads(subprocess.run([str(PLANE_FREE), "31", path], capture_output=True, text=True, timeout=120).stdout)
    check("N2_planted_Fp_plane_detected", not pfn["Fp_planes_certified_absent"], {k: pfn[k] for k in ("distinct_Fp_lines_in_Y0_through_S0", "lines_admitting_first_order_plane")})
    # N3
    b0 = d["blocks"][0]
    A = [[from_json_poly(f) for f in r] for r in b0["A"]]
    B = [[from_json_poly(f) for f in r] for r in b0["B"]]
    k0 = next(iter(A[0][0])) if A[0][0] else next(iter(A[0][1]))
    tgt = A[0][0] if A[0][0] else A[0][1]
    tgt[k0] = (tgt[k0] + 1) % p
    check("N3_corrupted_block_rejected", not check_mf(A, B, F, p), "A B != F I_8")
    # W3 / N4 original kernel
    ev, rc = kernel_eval(d["F"], d["P_target"], d["blocks"], p)
    check("W3_original_kernel_eval_PASS", ev.get("status") == "PASS" and ev.get("r12_mismatches") == 0 and ev.get("total_rank") == 64, ev)
    rp0 = HERE / "receipts" / "replay_heavy_receipt.json"
    if rp0.exists() and "h4_wrong_target_eval" in json.loads(rp0.read_text()):
        evb = json.loads(rp0.read_text())["h4_wrong_target_eval"]
        check("N4_wrong_target_rejected_replay", evb.get("status") != "PASS", evb.get("status"))
    # W7 stored / replay
    check("W7_stored_smooth_rank_304", d["smooth_dims"][25] == 0 and d["smooth_dims"][12] == 1751 and d["hessian_rank_total"] == 304
          and d["hessian_rank_pairs"] == [38] * 8 and d["conditions_rank"] == 447, {"rank": d["hessian_rank_total"], "pairs": d["hessian_rank_pairs"]})
    rp = HERE / "receipts" / "replay_heavy_receipt.json"
    if rp.exists():
        r = json.loads(rp.read_text())
        ins = r.get("h4_kernel_inspect", {})
        check("W7_replay_original_kernel_inspect", ins.get("smooth_sextic_fourfold") is True and ins.get("hessian_rank") == 304, ins)
    passed = sum(x["pass"] for x in RESULTS)
    receipt = {"verifier": "verify_h4_asym_witness.py", "checks_total": len(RESULTS), "checks_passed": passed,
               "p": p, "rank_H_P": d["hessian_rank_total"], "target_rank": 426, "gap_to_rigid": 426 - d["hessian_rank_total"],
               "capacity_bound": "rank <= h - 35 + s - e; here h = 447, s = 0, e = 108 (16 * 9 - 36), so rank <= 304",
               "data_sha256": hashlib.sha256((HERE / "data" / "h4_asym_p251_k8.json").read_bytes()).hexdigest(),
               "elapsed_s": round(time.time() - T0, 1), "results": RESULTS}
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / "h4_asym_witness_receipt.json").write_text(json.dumps(receipt, indent=1) + "\n")
    print(f"SUMMARY {passed}/{len(RESULTS)} in {round(time.time() - T0, 1)} s")
    return 0 if passed == len(RESULTS) else 1


if __name__ == "__main__":
    sys.exit(main())
