#!/usr/bin/env python3
"""gd_mult2_r32_classify.py: Task 1(b) of Wave 3d.  Reads the configurations found by src/gd_mult2_r32.cpp (rank-32 type
configurations with a row type of multiplicity 2), removes duplicates by canonical form (lib/gdtypes.canonical_form
with multiplicities, duals included), recomputes the generator-level consistency from the definitions, and runs the
psi-grading gate (lib/gdsolve.py, Theorem 5 of REPORT_W3C) on every configuration:
    no_P_term      a diagonal prod x equation has no term (no factorisation for psi != 0),
    gradable       integer psi-grading certificate (re-verified term by term): every factorisation moves in a
                   psi-family and has lam_psi = 0,
    NOT_GRADABLE   the class of the diagonal P loops is torsion: a candidate carrier (would trigger the coefficient
                   solve at psi = 5/3 over F_61, F_73).
Usage: python3 gd_mult2_r32_classify.py LOG [--workers=N] [--out=receipts/gd_mult2_r32_classify.json]"""
from __future__ import annotations

import itertools
import json
import multiprocessing as mp
import sys
import time
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
from gdsolve import System, psi_grading, verify_grading  # noqa: E402
from gdtypes import NV, canon, canonical_form, config_from_key, describe, dual_config, power_cells  # noqa: E402
import gdenum_ref as G  # noqa: E402


def parse_cfg_mult(line):
    """'CFG R m b r0..r5 ... C m b r0..r5 ...' -> (rows dict type -> mult, cols dict)"""
    tok = line.split()
    assert tok[0] == "CFG"
    rows, cols = {}, {}
    k = 1
    while k < len(tok):
        kind = tok[k]
        m = int(tok[k + 1])
        b = int(tok[k + 2])
        rho = canon([int(x) for x in tok[k + 3:k + 9]])
        (rows if kind == "R" else cols)[(b, rho)] = m
        k += 9
    return rows, cols


def expand(d):
    out = []
    for T, m in sorted(d.items()):
        out += [T] * m
    return out


def generator_consistency(rows, cols):
    """type-level checks of a rank-32 configuration with multiplicities: totals 32; for every symbol u every u-class
    has equal row and column multiplicity, and admits a perfect matching between row generators and column
    generators with position differences in [1,5] (greedy along the class is exact for interval structure: we check
    Hall's condition by brute force on the small classes); every row type has, for every symbol, power column types
    of total multiplicity >= its own multiplicity, and dually."""
    if sum(rows.values()) != 32 or sum(cols.values()) != 32:
        return False, "totals"
    pcs = power_cells(rows, cols)
    for u in range(NV):
        # u-classes: group by the type modulo Z e_u.  Position of T in its class: degree T[0] (e_u shifts degree by 1)
        def cls_key(T):
            # subtract T[0] e_u to normalise the degree to 0 (class representative)
            return G.add_e(T, u, -T[0])
        classes = {}
        for T, m in rows.items():
            classes.setdefault(cls_key(T), {"rows": [], "cols": []})["rows"] += [T[0]] * m
        for T, m in cols.items():
            classes.setdefault(cls_key(T), {"rows": [], "cols": []})["cols"] += [T[0]] * m
        for key, c in classes.items():
            if len(c["rows"]) != len(c["cols"]):
                return False, f"unbalanced class symbol {u}"
            # perfect matching with row - col in [1, 5]: bipartite matching by augmenting paths
            rs, cs = c["rows"], c["cols"]
            match = [-1] * len(cs)

            def try_assign(i, seen):
                for j in range(len(cs)):
                    if 1 <= rs[i] - cs[j] <= 5 and not seen[j]:
                        seen[j] = True
                        if match[j] < 0 or try_assign(match[j], seen):
                            match[j] = i
                            return True
                return False
            for i in range(len(rs)):
                if not try_assign(i, [False] * len(cs)):
                    return False, f"no matching in class of symbol {u}"
    for R, n in rows.items():
        for u in range(NV):
            tot = sum(cols[K] for (RR, K, s, e) in pcs if RR == R and s == u)
            if tot < n:
                return False, "row power column multiplicity"
    for K, m in cols.items():
        for u in range(NV):
            tot = sum(rows[R] for (R, KK, s, e) in pcs if KK == K and s == u)
            if tot < m:
                return False, "column power row multiplicity"
    return True, "ok"


def work(item):
    idx, key = item
    rows, cols = config_from_key(key)
    t0 = time.time()
    cons, why = generator_consistency(rows, cols)
    rl, cl = expand(rows), expand(cols)
    S = System(rl, cl)
    S.build_equations()
    unsat = S.unsatisfiable_diagonal()
    rec = {"index": idx, "describe": describe(rows, cols), "row_mults": sorted(Counter(rows.values()).items()), "col_mults": sorted(Counter(cols.values()).items()),
           "consistent": cons, "consistency_note": why, "n_vars": S.nvars, "n_unsatisfiable_diagonal": len(unsat)}
    if unsat:
        rec["verdict"] = "no_P_term"
        rec["unsatisfiable_kinds"] = sorted(Counter(S.rhs_kind(k) for k in unsat).items())
    else:
        g = psi_grading(S)
        ok = bool(g["solvable"]) and g.get("verify_violations", 1) == 0
        rec["verdict"] = "gradable" if ok else "NOT_GRADABLE"
        rec["n_constraints"] = g["n_constraints"]
        rec["rank"] = g["rank"]
        if ok:
            rec["scale"] = g["scale"]
            rec["nu_values"] = sorted(set(g["nu"]))
            bad = list(g["nu"])
            t = next(i for i, x in enumerate(S.vars) if x[0] == "A")
            bad[t] += 1
            rec["corrupted_certificate_violations"] = verify_grading(S, bad, g["scale"])
        else:
            rec["inconsistent_constraint_index"] = g.get("inconsistent_constraint_index")
    rec["elapsed_s"] = round(time.time() - t0, 1)
    return rec


def main(argv):
    logs = [a for a in argv[1:] if not a.startswith("--")]
    workers = int(next((a.split("=")[1] for a in argv if a.startswith("--workers=")), "4"))
    out = Path(next((a.split("=")[1] for a in argv if a.startswith("--out=")), str(HERE / "receipts" / "gd_mult2_r32_classify.json")))
    t0 = time.time()
    raw = []
    summaries = []
    for lg in logs:
        for line in Path(lg).read_text().splitlines():
            if line.startswith("CFG "):
                raw.append(parse_cfg_mult(line))
            elif line.startswith("SUMMARY"):
                summaries.append(line)
    print(f"{len(raw)} raw configurations from {len(logs)} logs", flush=True)
    keys = {}
    for rows, cols in raw:
        k = canonical_form(rows, cols, use_dual=True)
        keys.setdefault(k, 0)
        keys[k] += 1
    print(f"{len(keys)} canonical configurations (duals identified) ({time.time()-t0:.1f}s)", flush=True)
    items = list(enumerate(sorted(keys)))
    with mp.Pool(workers) as pool:
        recs = pool.map(work, items)
    verdicts = Counter(r["verdict"] for r in recs)
    rec = {"logs": logs, "summaries": summaries, "n_raw": len(raw), "n_canonical": len(keys), "multiplicity_of_canonical_forms": sorted(keys.values()),
           "verdicts": dict(verdicts), "all_consistent": all(r["consistent"] for r in recs), "configs": recs,
           "configs_keys": [G.key_to_json(k) for _, k in items], "elapsed_s": round(time.time() - t0, 1)}
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(rec, indent=1, default=str))
    for r in recs:
        print(r["index"], r["verdict"], "row mults", r["row_mults"], "col mults", r["col_mults"], "consistent", r["consistent"], r["describe"]["power_degrees"],
              "jac", r["describe"]["n_jacobian"], "prodx", r["describe"]["n_prodx"], f"({r['elapsed_s']}s)")
    print("verdicts:", dict(verdicts), "wrote", out)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
