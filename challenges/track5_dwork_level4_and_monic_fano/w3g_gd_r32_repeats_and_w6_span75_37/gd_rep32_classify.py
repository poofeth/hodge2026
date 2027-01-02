#!/usr/bin/env python3
"""gd_rep32_classify.py: classes, structure checks and grading gates of the rank-32 configurations with a repeated
power symbol (Wave 3g, Task 1a), and the record data/gd_w3g_rep32.json.

  python3 gd_rep32_classify.py [--struct=logs/rep32_full.json] [--generic=logs/ra/repeat_n6_r32.log]
                               [--variants=a.json,b.json,..] [--out=data/gd_w3g_rep32.json]

 1. Every configuration of the structured search (gd_rep32_search.py) and of the generic search
    (src/gd_ra_enum.cpp with the repeat seeds of gd_ra_seeds.py) is re-verified from the definition (axis condition
    (N1) on every line, multiplicity-free, rank 32, a row with a repeat) and reduced to its canonical form under
    S_6 and translations, and under S_6, translations and duality.
 2. The two lists of classes are compared with each other and with the Koszul configurations K(x,3,3,3,3,3).
 3. For one representative per class: cell census, level profiles (Theorem 28), the two-level lemma on the pairs
    with two levels, the structure of Theorem 29 at EVERY row with a repeat, and the grading gate of Wave 3c
    (exact rational gate of lib/gdsolve.py, with an integer certificate that is verified term by term, and the C++
    gate of Wave 3e as a second implementation).
"""
from __future__ import annotations

import json
import sys
import time
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
import gdrep as G  # noqa: E402


def structure_at(rows, cols, R0, a):
    """Theorem 29 at the row R0 with a repeat in the symbol a: returns dict(ok, why, parameters)"""
    rset, cset = set(rows), set(cols)
    pc = {u: G.power_columns(R0, cset, u) for u in range(G.NV)}
    if len(pc[a]) != 2 or any(len(pc[u]) != 1 for u in range(G.NV) if u != a):
        return {"ok": False, "why": "columns of R_0"}
    (d1, K1), (d2, K2) = pc[a]
    ln = G.lines(rows, cols, [a])[(a, G.line_key(R0, a))]
    if len(ln[0]) != 2 or sorted(ln[1]) != sorted([K1[0], K2[0]]):
        return {"ok": False, "why": "a-line of R_0"}
    s = [x for x in ln[0] if x != R0[0]][0] - R0[0]
    R1 = G.add_e(R0, a, s)
    pc1 = {u: G.power_columns(R1, cset, u) for u in range(G.NV) if u != a}
    if any(len(v) != 1 for v in pc1.values()):
        return {"ok": False, "why": "columns of R_1"}
    others = [u for u in range(G.NV) if u != a]
    d = {u: pc[u][0][0] for u in others}
    dp = {u: pc1[u][0][0] for u in others}
    Ku = {u: pc[u][0][1] for u in others}
    Kpu = {u: pc1[u][0][1] for u in others}
    pred = {R0, R1}
    f = {}
    for i, Ki in enumerate((K1, K2)):
        for u in others:
            srv = G.power_rows(Ki, rset, u)
            if len(srv) != 1:
                return {"ok": False, "why": "servers of (K_i, u)"}
            f[(i + 1, u)] = srv[0][0]
            pred.add(srv[0][1])
    for u in others:
        for v in others:
            if u < v:
                pred.add(G.add_e(Ku[u], v, 6 - d[v]))
                pred.add(G.add_e(Kpu[u], v, 6 - dp[v]))
    if pred != rset or len(pred) != 32:
        return {"ok": False, "why": "row set"}
    kinds = []
    for u in others:
        f1, f2 = f[(1, u)], f[(2, u)]
        kinds.append("E" if (d[u] == dp[u] and f1 == f2 == 6 - d[u]) else ("D1" if (f1 == 6 - d[u] and f2 == 6 - dp[u]) else ("D2" if (f2 == 6 - d[u] and f1 == 6 - dp[u]) else "other")))
    return {"ok": True, "d1": d1, "d2": d2, "s": s, "d": [d[u] for u in others], "dp": [dp[u] for u in others], "fibre_kinds": kinds}


def two_level_check(rows, cols):
    """Theorem 31 on the pairs with exactly two levels: d_z + d_w = 6 on every row and column, no repeat in z, w"""
    rset, cset = set(rows), set(cols)
    n_pairs, ok = 0, True
    for z in range(G.NV):
        for w in range(z + 1, G.NV):
            if len({G.level(T, z, w) for T in rows + cols}) != 2:
                continue
            n_pairs += 1
            for R in rows:
                a, b = G.power_columns(R, cset, z), G.power_columns(R, cset, w)
                if len(a) != 1 or len(b) != 1 or a[0][0] + b[0][0] != 6:
                    ok = False
            for K in cols:
                a, b = G.power_rows(K, rset, z), G.power_rows(K, rset, w)
                if len(a) != 1 or len(b) != 1 or a[0][0] + b[0][0] != 6:
                    ok = False
    return {"two_level_pairs": n_pairs, "ok": ok}


def gate_record(rows, cols, cpp=True):
    import gdgate
    from gdsolve import System, psi_grading, verify_grading
    S = System(rows, cols)
    S.build_equations()
    out = {"n_vars": S.nvars, "n_eqs": len(S.eqs), "n_terms": sum(len(t) for t in S.eqs.values())}
    unsat = S.unsatisfiable_diagonal()
    out["diag_sixth_without_term"] = sum(1 for k in unsat if S.rhs_kind(k) == "one")
    out["diag_P_without_term"] = sum(1 for k in unsat if S.rhs_kind(k) == "psi")
    # terms of the diagonal equations: how many x_v^6 equations have two terms (the repeats)
    out["diag_sixth_terms"] = dict(sorted(Counter(len(t) for k, t in S.eqs.items() if S.rhs_kind(k) == "one").items()))
    out["diag_P_terms"] = dict(sorted(Counter(len(t) for k, t in S.eqs.items() if S.rhs_kind(k) == "psi").items()))
    if out["diag_sixth_without_term"]:
        out["verdict"] = "incomplete"
    elif out["diag_P_without_term"]:
        out["verdict"] = "no_P_term"
    else:
        g = psi_grading(S)
        out["n_constraints"] = g["n_constraints"]
        if g["solvable"]:
            bad = verify_grading(S, g["nu"], g["scale"])
            out.update({"verdict": "gradable" if bad == 0 else "unresolved", "scale": g["scale"], "certificate_violations": bad,
                        "nu_min": min(g["nu"]), "nu_max": max(g["nu"]), "nu_histogram": dict(sorted(Counter(g["nu"]).items())),
                        "nu": list(g["nu"])})
            # planted fault: a changed weight must be rejected
            nu2 = list(g["nu"])
            i = next(i for i, v in enumerate(S.vars) if any(i in t for terms in S.eqs.values() for t in terms[:1]))
            nu2[i] += 1
            out["corrupted_certificate_violations"] = verify_grading(S, nu2, g["scale"])
        else:
            out["verdict"] = "NOT_GRADABLE"
    if cpp:
        try:
            r = gdgate.run_gate([("x", rows, cols)], threads=1)[0]
            out["cpp_gate_verdict"] = r.get("verdict")
        except Exception as e:  # noqa: BLE001
            out["cpp_gate_verdict"] = f"error: {e}"
    return out


def main(argv):
    opt = lambda name, default: next((x.split("=", 1)[1] for x in argv if x.startswith(f"--{name}=")), default)  # noqa: E731
    struct = Path(opt("struct", str(HERE / "logs" / "rep32_full.json")))
    generic = Path(opt("generic", str(HERE / "logs" / "ra" / "repeat_n6_r32.log")))
    out = Path(opt("out", str(HERE / "data" / "gd_w3g_rep32.json")))
    variants = [Path(x) for x in opt("variants", "").split(",") if x]
    t0 = time.time()
    rec = {}
    st = json.loads(struct.read_text())
    rec["structured"] = {"options": st["options"], "n_cases": len(st["cases"]), "total": st["total"], "fibre_types": st["fibre_types"], "n_found": st["n_found"],
                         "per_case": st["per_case"], "configs": st["configs"],
                         "per_case_found": {str(c["case"]): c["found"] for c in st["per_case"] if c["found"]}}
    rec["structured_variants"] = []
    for v in variants:
        if v.exists():
            d = json.loads(v.read_text())
            rec["structured_variants"].append({"file": v.name, "options": d["options"], "n_cases": len(d["cases"]), "total": d["total"], "n_found": d["n_found"],
                                               "cfgs": sorted(c["cfg"] for c in d["configs"])})
    base = sorted(c["cfg"] for c in st["configs"])
    for v in rec["structured_variants"]:
        v["same_configurations_as_default"] = v.pop("cfgs") == base

    def classes_of(cfgs):
        out_nd, out_d = {}, {}
        for line in cfgs:
            rows, cols = G.parse_cfg(line)
            assert len(rows) == 32 and len(set(rows)) == 32 and len(set(cols)) == 32 and G.is_ra_configuration(rows, cols)
            assert any(x[0] == "row" for x in G.repeats(rows, cols))
            out_nd.setdefault(G.canonical_form(rows, cols, use_dual=False), line)
            out_d.setdefault(G.canonical_form(rows, cols, use_dual=True), line)
        return out_nd, out_d

    s_nd, s_d = classes_of(base)
    rec["structured"]["classes_S6_translation"] = len(s_nd)
    rec["structured"]["classes_with_duality"] = len(s_d)
    if generic.exists():
        sys.path.insert(0, str(HERE))
        res, cfgs, summary = [], [], None
        for line in generic.read_text().splitlines():
            if line.startswith("RESULT"):
                res.append(dict(x.split("=") for x in line.split()[1:]))
            elif line.startswith("SEEDCFG"):
                cfgs.append((line.split()[1], line[line.index(" CFG ") + 1:]))
            elif line.startswith("SUMMARY"):
                summary = dict(x.split("=") for x in line.split()[1:])
        g_nd, g_d = classes_of([c for _, c in cfgs])
        rec["generic"] = {"n_seeds": len(res), "complete": summary is not None and len(res) == 1260 and not any(int(r["capped"]) for r in res),
                          "nodes": sum(int(r["nodes"]) for r in res), "max_nodes_seed": max(((int(r["nodes"]), r["id"]) for r in res), default=None),
                          "nodes_by_seed": {r["id"]: int(r["nodes"]) for r in res}, "cfgs": [[sid, c] for sid, c in cfgs],
                          "found": len(cfgs), "found_by_seed": {sid: sum(1 for s, _ in cfgs if s == sid) for sid in sorted({s for s, _ in cfgs})},
                          "ranks": sorted({int(c.split()[1]) for _, c in cfgs}), "classes_S6_translation": len(g_nd), "classes_with_duality": len(g_d),
                          "equal_to_structured_classes": set(g_nd) == set(s_nd)}
    # Koszul identification
    kos = {}
    for x in (1, 2, 4, 5):
        rows, cols = G.koszul_config((x, 3, 3, 3, 3, 3))
        kos[x] = (G.canonical_form(rows, cols, use_dual=False), G.canonical_form(rows, cols, use_dual=True))
    rec["koszul_same_class_without_duality"] = {"K1=K5": kos[1][0] == kos[5][0], "K2=K4": kos[2][0] == kos[4][0], "K1=K2": kos[1][0] == kos[2][0]}
    items = []
    for key, line in sorted(s_nd.items()):
        rows, cols = G.parse_cfg(line)
        name = next((f"K({x},3,3,3,3,3)" for x in (1, 2) if kos[x][0] == key), None) or next((f"K({x},3,3,3,3,3)" for x in (4, 5) if kos[x][0] == key), "unknown")
        lt = G.check_level_theorem(rows, cols)
        rep = G.repeats(rows, cols)
        sts = [structure_at(rows, cols, x[1], x[2]) for x in rep if x[0] == "row"]
        drows, dcols = G.dual(rows, cols)
        dsts = [structure_at(drows, dcols, x[1], x[2]) for x in G.repeats(drows, dcols) if x[0] == "row"]
        it = {"name": name, "rep": line, "describe": G.describe(rows, cols), "level_theorem_ok": lt["ok"],
              "level_profiles": sorted((list(k), v) for k, v in Counter(lt["profiles"].values()).items()),
              "profiles_pairs_with_repeat_symbol": sorted({lt["profiles"][k] for k in lt["profiles"] if 0 in k}),
              "two_level": two_level_check(rows, cols),
              "structure_rows_checked": len(sts), "structure_ok": all(s["ok"] for s in sts),
              "structure_parameters": sorted({(s["d1"], s["d2"], s["s"], tuple(s["d"]), tuple(s["dp"]), tuple(s["fibre_kinds"])) for s in sts if s["ok"]}),
              "dual_structure_rows_checked": len(dsts), "dual_structure_ok": all(s["ok"] for s in dsts),
              "self_dual_class": G.canonical_form(rows, cols, use_dual=False) == G.canonical_form(drows, dcols, use_dual=False),
              "gate": gate_record(rows, cols)}
        items.append(it)
        print(name, it["describe"], it["level_profiles"], it["two_level"], "structure", it["structure_ok"], it["structure_parameters"], "gate", {k: v for k, v in it["gate"].items() if k not in ("nu_histogram", "nu")}, flush=True)
    rec["classes"] = items
    rec["elapsed_s"] = round(time.time() - t0, 1)
    out.write_text(json.dumps(rec, indent=0, default=str))
    print(json.dumps({k: (v if k != "generic" else {kk: vv for kk, vv in v.items() if kk not in ("nodes_by_seed", "cfgs")}) for k, v in rec.items() if k not in ("classes", "structured")}, default=str)[:3000])
    print("wrote", out)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
