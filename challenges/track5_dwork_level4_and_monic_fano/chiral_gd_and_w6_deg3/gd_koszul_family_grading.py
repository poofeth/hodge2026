#!/usr/bin/env python3
"""gd_koszul_family_grading.py: the psi-grading gate (lib/gdsolve.py, Theorem 5 of REPORT_W3C.md) on ALL generalised
Koszul type configurations K(d) of rank 32 of the Dwork sextic.

K(d), d in [1,5]^6, is the type configuration of the tensor product of the rank-one factorisations
(x_u^(d_u), x_u^(6 - d_u)): rows sum_{u in S} d_u e_u - 3 |S| (|S| even), columns the same with |S| odd and one
more shift.  Up to the S_6 symmetry d is sorted: 210 configurations.  For each of them ALL cells allowed by the
types are taken (Jacobian components, prodx cells, one-sided cells) and the verdict is one of
    no_P_term   a diagonal prod x equation has no term: no factorisation of F_psi, psi != 0, on these types;
    gradable    an integer psi-grading exists (re-verified term by term): every factorisation on these types moves in
                an algebraic psi-family and has lam_psi = 0;
    NOT_GRADABLE  (would be a candidate support for a rigid object).
Result: 182 gradable (exactly the d with a degree 1 or 5), 28 without prod x term (all degrees in {2,3,4}), none
non-gradable.  So the whole "mixed Clifford / Koszul" family of rank-32 supports is blind to V_0.
Writes receipts/gd_koszul_family_grading.json; exit 0 iff the verdicts are as stated and every certificate verifies.
Options: --workers=N (default 4).
"""
from __future__ import annotations

import itertools
import json
import multiprocessing as mp
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
from gdsolve import System, psi_grading, verify_grading  # noqa: E402
from gdtypes import NV, canon  # noqa: E402


def koszul_config(d):
    rows, cols = [], []
    for k in range(0, NV + 1):
        for S in itertools.combinations(range(NV), k):
            v = [d[u] if u in S else 0 for u in range(NV)]
            if k % 2 == 0:
                rows.append((sum(v) - 3 * k, canon(v)))
            else:
                cols.append((sum(v) - 3 * (k + 1), canon(v)))
    return rows, cols


def work(d):
    rows, cols = koszul_config(d)
    dup = (len(rows) - len(set(rows))) + (len(cols) - len(set(cols)))
    S = System(rows, cols)
    S.build_equations()
    unsat = len(S.unsatisfiable_diagonal())
    if unsat:
        return {"d": list(d), "duplicate_types": dup, "n_vars": S.nvars, "verdict": "no_P_term", "unsatisfiable_diagonal": unsat}
    g = psi_grading(S)
    ok = bool(g["solvable"]) and g["verify_violations"] == 0
    rec = {"d": list(d), "duplicate_types": dup, "n_vars": S.nvars, "n_constraints": g["n_constraints"], "verdict": "gradable" if ok else "NOT_GRADABLE",
           "scale": g.get("scale")}
    if ok:
        # planted fault: a corrupted certificate must be rejected
        bad = list(g["nu"])
        t = next(i for i, x in enumerate(S.vars) if x[0] == "A")
        bad[t] += 1
        rec["corrupted_certificate_violations"] = verify_grading(S, bad, g["scale"])
        rec["nu_range"] = [min(g["nu"]), max(g["nu"])]
    return rec


def main():
    t0 = time.time()
    workers = 4
    for a in sys.argv[1:]:
        if a.startswith("--workers="):
            workers = int(a.split("=")[1])
    ds = list(itertools.combinations_with_replacement(range(1, 6), NV))
    with mp.Pool(workers) as pool:
        out = sorted(pool.imap_unordered(work, ds), key=lambda r: r["d"])
    verdicts = {}
    for r in out:
        verdicts[r["verdict"]] = verdicts.get(r["verdict"], 0) + 1
    jac = lambda d: bool(set(d) & {1, 5})  # noqa: E731
    grad_ok = all((r["verdict"] == "gradable") == jac(r["d"]) for r in out)
    nop_ok = all((r["verdict"] == "no_P_term") == (not jac(r["d"])) for r in out)
    fault_ok = all(r.get("corrupted_certificate_violations", 1) > 0 for r in out if r["verdict"] == "gradable")
    dup = [r["d"] for r in out if r["duplicate_types"]]
    ok = len(out) == 210 and verdicts == {"gradable": 182, "no_P_term": 28} and grad_ok and nop_ok and fault_ok and dup == [[3] * 6]
    rec = {"checks": {"G1_all_210_generalised_koszul_configurations": {"passed": bool(ok), "detail": {
        "n_configurations": len(out), "verdicts": verdicts, "gradable_iff_a_degree_1_or_5": grad_ok, "no_P_term_iff_all_degrees_in_2_3_4": nop_ok,
        "corrupted_certificates_rejected": fault_ok, "configurations_with_duplicate_types": dup,
        "max_n_vars": max(r["n_vars"] for r in out), "scales": sorted({r["scale"] for r in out if r["verdict"] == "gradable"})}}},
        "all_passed": bool(ok), "per_configuration": out, "elapsed_s": round(time.time() - t0, 1)}
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / "gd_koszul_family_grading.json").write_text(json.dumps(rec, indent=0))
    print(f"[{'PASS' if ok else 'FAIL'}] G1_all_210_generalised_koszul_configurations: {json.dumps(rec['checks']['G1_all_210_generalised_koszul_configurations']['detail'])}")
    print("ALL PASSED" if ok else "SOME CHECKS FAILED", f"({rec['elapsed_s']}s)")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
