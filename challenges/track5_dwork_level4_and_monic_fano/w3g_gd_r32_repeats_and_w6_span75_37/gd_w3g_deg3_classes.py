#!/usr/bin/env python3
"""gd_w3g_deg3_classes.py: classes and gates of the in-class six-symbol configurations with degree 3 in a set S of
symbols, from the output of src/gd_deg3_enum.cpp (Wave 3g, Task 1b).

  python3 gd_w3g_deg3_classes.py LOG [--out=data/x.json] [--threads=N] [--procs=N] [--max-rank=R] [--no-gate] [--no-slice]

LOG holds the lines 'RR n  b r0..r5  ...' (a set RR of representatives modulo Lambda' = {3 n : n in Z^S, sum n = 0})
and the SUMMARY line with S.  For every set the six-symbol configuration X is built from the definitions
(rows = RR + Lambda', columns = rows - 3 e_s), re-verified (complete, repeat-free, multiplicity-free, degree 3 in S,
Theorem 18, Theorems 31 and 32), and the configurations are grouped into classes under S_6, translations and
duality.  Per class: rank, degree census, long pairs, level profiles, components, recognition of the known
classes, the number of generators without Jacobian and without prodx cell, the C++ gate of Wave 3e
(no_P_term / gradable / NOT_GRADABLE) and, for NOT_GRADABLE, the gate modulo unipotent gauge with replay.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
import gdlevels as L  # noqa: E402
import gdtwolevel as TW  # noqa: E402
import gdtypes as GT  # noqa: E402


def parse_log(path):
    sets, summ = [], None
    for line in Path(path).read_text().splitlines():
        if line.startswith("RR "):
            tok = line.split()
            n = int(tok[1])
            vals = [int(x) for x in tok[2:]]
            assert len(vals) == 7 * n
            sets.append([(vals[7 * i], L.canon(vals[7 * i + 1:7 * i + 7])) for i in range(n)])
        elif line.startswith("SUMMARY"):
            summ = dict(kv.split("=", 1) for kv in line.split()[1:])
    return sets, summ


def lambda_elements(S):
    """the elements 3 n, n in Z^S, sum n = 0, of Gamma (as types), 2^(|S|-1) of them"""
    S = list(S)
    out = {L.ZERO}
    frontier = [L.ZERO]
    while frontier:
        T = frontier.pop()
        for a, b in itertools.combinations(S, 2):
            Y = L.add_e(L.add_e(T, a, 3), b, -3)
            if Y not in out:
                out.add(Y)
                frontier.append(Y)
    return sorted(out)


def add_types(A, B):
    return (A[0] + B[0], L.canon([x + y for x, y in zip(A[1], B[1])]))


def lift(RR, S, lam=None):
    lam = lam or lambda_elements(S)
    rows = sorted({add_types(R, X) for R in RR for X in lam})
    cols = sorted({L.add_e(R, S[0], -3) for R in rows})
    return rows, cols


def translation_key(RR, S, lam):
    """canonical form of the set RR modulo Lambda' under translations (every element as base point)"""
    lamset = lam
    best = None
    for B in RR:
        reps = []
        for R in RR:
            D = L.sub_types(R, B)
            reps.append(min(add_types(D, X) for X in lamset))
        k = tuple(sorted(reps))
        if best is None or k < best:
            best = k
    return best


def census(rows, cols):
    syms = tuple(range(6))
    rl, cl = L.links(rows, cols, syms)
    t = L.check_theorem18(rows, cols, syms)
    cyc = {f"{u}{v}": sorted(Counter(L.cycle_type(rows, cols, u, v, (rl, cl))).items()) for u, v in itertools.combinations(syms, 2)}
    rd, cd = {R: 1 for R in rows}, {K: 1 for K in cols}
    jac = GT.jacobian_cells(rd, cd)
    prx = GT.prodx_cells(rd, cd)
    okall, rok, cok = GT.has_prodx_everywhere(rd, cd)
    return {"rank": len(rows), "theorem18_ok": bool(t["ok"]),
            "level_profiles": sorted((list(k), v) for k, v in Counter(t["profiles"].values()).items()),
            "long_pairs": {k: v for k, v in cyc.items() if any(x > 2 for x, _ in v)},
            "degree_census_by_symbol": {str(u): sorted(Counter(rl[R][u][1] for R in rows).items()) for u in syms},
            "degree3_symbols": list(TW.degree3_symbols(rows, cols)),
            "n_components": len(L.components(rows, cols, syms)),
            "n_jacobian_cells": len(jac), "n_prodx_cells": len(prx),
            "rows_without_P_cell": sum(1 for v in rok.values() if not v), "cols_without_P_cell": sum(1 for v in cok.values() if not v),
            "every_generator_has_P_cell": bool(okall)}


def slice_one(job):
    import gdslice
    from gdsolve import System
    ident, rows, cols = job
    t1 = time.time()
    S = System(rows, cols)
    S.build_equations()
    sr = gdslice.sliced_gate(rows, cols, S)
    one = {"id": ident, "verdict": sr.get("verdict"), "n_vars": sr.get("n_vars"), "n_generators": sr.get("n_generators"), "n_peeled": sr.get("n_peeled"), "n_discarded": sr.get("n_discarded"),
           "n_forced_zero": sr.get("n_forced_zero"), "n_active": sr.get("n_active"), "scale": sr.get("scale"), "nu_min": sr.get("nu_min"), "nu_max": sr.get("nu_max"),
           "dead_P_equations": sr.get("dead_P_equations")}
    if sr.get("verdict") == "gradable_after_slice":
        rp = gdslice.verify_slice_certificate(rows, cols, gdslice.certificate(S, sr), S)
        one["replay_valid"] = bool(rp.get("steps_valid") and rp.get("grading_entries_valid") and rp.get("grading_violations") == 0 and rp.get("dead_P_equations") == 0)
    one["elapsed_s"] = round(time.time() - t1, 1)
    return one


def canon_one(job):
    rows, cols = job
    return L.canonical_form(rows, cols, range(6), use_dual=True)


def main(argv):
    if not argv:
        print(__doc__)
        return 2
    opt = lambda name, default: next((a.split("=", 1)[1] for a in argv if a.startswith(f"--{name}=")), default)  # noqa: E731
    out, threads, procs = opt("out", None), int(opt("threads", "4")), int(opt("procs", "1"))
    max_rank = int(opt("max-rank", "999"))
    t0 = time.time()
    sets, summ = parse_log(argv[0])
    S = tuple(int(c) for c in summ["S"])
    lam = lambda_elements(S)
    assert len(lam) == 2 ** (len(S) - 1)
    # translation classes of the sets
    tclasses = {}
    for RR in sets:
        tclasses.setdefault(translation_key(RR, S, lam), []).append(RR)
    by_n = Counter(len(k) for k in tclasses)
    print(f"S = {S}: {len(sets)} sets, {len(tclasses)} translation classes, by |RR|: {sorted(by_n.items())}  [{time.time() - t0:.1f}s]", flush=True)
    # every set of size n must be found n / |translation stabiliser| times
    multiplicity_ok = all(len(v) <= len(k) and len(k) % len(v) == 0 for k, v in tclasses.items())
    configs, bad = [], 0
    for k in sorted(tclasses):
        rows, cols = lift(list(k), S, lam)
        ok = len(rows) == len(cols) == len(lam) * len(k) and L.is_configuration(rows, cols, range(6))
        if ok:
            rl, _ = L.links(rows, cols, range(6))
            ok = all(rl[R][s][1] == 3 for R in rows for s in S)
        if not ok:
            bad += 1
            continue
        if len(rows) <= max_rank:
            configs.append((rows, cols))
    print(f"{len(configs)} configurations re-verified from the definitions (rank <= {max_rank}), {bad} invalid  [{time.time() - t0:.1f}s]", flush=True)
    if procs > 1:
        import multiprocessing as mp
        with mp.Pool(procs) as pool:
            keys = pool.map(canon_one, configs, chunksize=4)
    else:
        keys = [canon_one(c) for c in configs]
    classes = {}
    for (rows, cols), key in zip(configs, keys):
        classes.setdefault(key, {"raw": 0, "rep": L.cfg_line(rows, cols)})["raw"] += 1
    print(f"{len(classes)} classes under S_6, translations and duality: by rank {sorted(Counter(len(k[0]) for k in classes).items())}  [{time.time() - t0:.1f}s]", flush=True)
    items = []
    t31v = t32v = 0
    for key, v in sorted(classes.items(), key=lambda kv: (len(kv[0][0]), kv[0])):
        rows, cols = L.parse_cfg(v["rep"])
        d = census(rows, cols)
        a = TW.check_theorem31(rows, cols)
        b = TW.check_theorem32(rows, cols)
        t31v += bool(a["violations"])
        t32v += bool(b.get("applies") and not b.get("ok"))
        d.update({"raw_translation_classes": v["raw"], "rep": v["rep"], "two_level_pairs": len(a["two_level_pairs"]), "theorem31_ok": not a["violations"],
                  "theorem32_ok": bool(b.get("ok", True)), "alpha_cycles": [(o["u"], o["alpha_cycles"]) for o in b.get("orbits", [])]})
        items.append(d)
    if "--no-gate" not in argv and items:
        import gdgate
        res = gdgate.run_gate([(f"c{i}", *L.parse_cfg(d["rep"])) for i, d in enumerate(items)], threads=threads)
        for d, r in zip(items, res):
            d["gate"] = {k: r.get(k) for k in r if k != "nu"}
        ng = [(f"c{i}", *L.parse_cfg(d["rep"])) for i, d in enumerate(items) if d["gate"].get("verdict") == "NOT_GRADABLE"]
        if ng and "--no-slice" not in argv:
            if procs > 1:
                import multiprocessing as mp
                with mp.Pool(procs) as pool:
                    sl = pool.map(slice_one, ng, chunksize=1)
            else:
                sl = [slice_one(j) for j in ng]
            by = {o["id"]: o for o in sl}
            for i, d in enumerate(items):
                if f"c{i}" in by:
                    d["slice"] = by[f"c{i}"]
    rec = {"S": list(S), "enumerator_summary": summ, "n_sets": len(sets), "n_translation_classes": len(tclasses), "translation_classes_by_size": sorted(by_n.items()),
           "base_point_multiplicity_ok": bool(multiplicity_ok), "n_invalid": bad, "n_classes": len(classes), "classes_by_rank": sorted(Counter(d["rank"] for d in items).items()),
           "theorem31_violations": t31v, "theorem32_violations": t32v,
           "verdicts_by_rank": {str(r): dict(Counter(d.get("gate", {}).get("verdict") for d in items if d["rank"] == r)) for r in sorted({d["rank"] for d in items})},
           "every_generator_has_P_cell_by_rank": {str(r): sum(1 for d in items if d["rank"] == r and d["every_generator_has_P_cell"]) for r in sorted({d["rank"] for d in items})},
           "slice_verdicts": dict(Counter(d["slice"]["verdict"] for d in items if "slice" in d)),
           "slice_replays_valid": sum(1 for d in items if d.get("slice", {}).get("replay_valid")),
           "items": items, "elapsed_s": round(time.time() - t0, 1)}
    for d in items:
        print(f"  rank {d['rank']} comps {d['n_components']} deg3 {d['degree3_symbols']} long {list(d['long_pairs'])} jac/prodx {d['n_jacobian_cells']}/{d['n_prodx_cells']} "
              f"noP rows/cols {d['rows_without_P_cell']}/{d['cols_without_P_cell']} gate {d.get('gate', {}).get('verdict')} unsat_psi {d.get('gate', {}).get('unsat_psi')} "
              f"slice {d.get('slice', {}).get('verdict')} {d.get('slice', {}).get('replay_valid')}", flush=True)
    print(json.dumps({k: v for k, v in rec.items() if k != "items"}))
    if out:
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        Path(out).write_text(json.dumps(rec, indent=1, default=str))
        print("wrote", out)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
