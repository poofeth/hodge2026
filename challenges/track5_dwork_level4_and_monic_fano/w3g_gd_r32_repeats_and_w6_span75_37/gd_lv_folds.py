#!/usr/bin/env python3
"""gd_lv_folds.py: folded configurations Fold(X (x) K(3,...,3)) and their grading gates (Wave 3f).

FOLD.  Let X be a configuration in n < 6 symbols and K(3,...,3) the Koszul configuration of degree 3 in the other
6 - n symbols.  If every type of the tensor product X (x) K(3,...,3) occurs exactly twice (rows and columns), the
sets of its types form a six-symbol configuration of half the rank, 2^(5-n) rank(X) / ... = rank(X) 2^(6-n) / 2.
The Kummer biplane is the fold of K(3,3,3,3,3,3) (Wave 3c); the new examples are folds of longer cycles and of
three-symbol configurations.  A fold has degree 3 in the 6 - n Koszul symbols, so its prod x terms can only come
from Jacobian cells (degree 1 or 5) in the symbols of X.

  python3 gd_lv_folds.py cycles K [--out=FILE] [--threads=N] [--procs=N]
        all cycles C_K(dx; fy) in the symbols 0, 1 with K = 2 m, (dx, fy) of period m and
        dx_0 + .. + dx_(m-1) = fy_0 + .. + fy_(m-1) = 3 mod 6 (the half-period condition), folded with
        K_4(3,3,3,3): rank 8 K.
  python3 gd_lv_folds.py classes CLASSES.json RANKS [--out=FILE] ...
        every class of the given ranks of a three-symbol or four-symbol class file, folded with K(3,..,3).
In both modes: which products fold, whether the fold is a complete repeat-free configuration, classes under S_6,
translations and duality, the C++ gate, and the gate modulo unipotent gauge for the NOT_GRADABLE classes.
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


def fold(X, rest):
    K = L.koszul_config((3,) * len(rest), rest)
    tr, tc = L.tensor_config(X, K)
    mr, mc = Counter(tr), Counter(tc)
    if set(mr.values()) != {2} or set(mc.values()) != {2}:
        return None
    rows, cols = sorted(mr), sorted(mc)
    if not L.is_configuration(rows, cols, range(6)):
        return None
    return rows, cols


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


def main(argv):
    if len(argv) < 2:
        print(__doc__)
        return 2
    opt = lambda name, default: next((a.split("=", 1)[1] for a in argv if a.startswith(f"--{name}=")), default)  # noqa: E731
    out, threads, procs = opt("out", None), int(opt("threads", "4")), int(opt("procs", "1"))
    t0 = time.time()
    cands = []                                                    # (label, X, rest)
    if argv[0] == "cycles":
        k = int(argv[1])
        m = k // 2
        assert k == 2 * m
        halves = [h for h in itertools.product(range(1, 6), repeat=m) if sum(h) % 6 == 3]
        for dx in halves:
            for fy in halves:
                if sum(dx) != sum(fy):
                    continue
                X = L.cycle_config(dx * 2, fy * 2, 0, 1)
                if len(set(X[0])) != k or len(set(X[1])) != k or not L.is_configuration(X[0], X[1], (0, 1)):
                    continue
                if L.cycle_type(X[0], X[1], 0, 1) != (k,):
                    continue
                cands.append((f"C{k}({','.join(map(str, dx))};{','.join(map(str, fy))})", X, (2, 3, 4, 5)))
    else:
        js = json.loads(Path(argv[1]).read_text())
        for rk in argv[2].split(","):
            for i, d in enumerate(js["ranks"][rk]["items"]):
                X = L.parse_cfg(d["rep"])
                n = js["nsym"]
                cands.append((f"n{n}_r{rk}_c{i}", X, tuple(range(n, 6))))
    folds, classes = 0, {}
    for label, X, rest in cands:
        f = fold(X, rest)
        if f is None:
            continue
        folds += 1
        key = L.canonical_form(f[0], f[1], range(6), use_dual=True)
        classes.setdefault(key, {"labels": [], "rep": L.cfg_line(*f)})["labels"].append(label)
    print(f"{len(cands)} candidates, {folds} fold to a six-symbol configuration, {len(classes)} classes  [{time.time() - t0:.1f}s]", flush=True)
    items = []
    for key, v in sorted(classes.items()):
        rows, cols = L.parse_cfg(v["rep"])
        rl, _ = L.links(rows, cols, range(6))
        t = L.check_theorem18(rows, cols, range(6))
        jac_rows = sum(1 for R in rows if any(rl[R][u][1] in (1, 5) for u in range(6)))
        items.append({"rank": len(rows), "labels": v["labels"][:12], "n_labels": len(v["labels"]), "rep": v["rep"], "theorem18_ok": bool(t["ok"]),
                      "level_profiles": sorted((list(k), c) for k, c in Counter(t["profiles"].values()).items()),
                      "degree_census": sorted(Counter(rl[R][u][1] for R in rows for u in range(6)).items()), "rows_with_a_jacobian_cell": jac_rows,
                      "n_components": len(L.components(rows, cols, range(6)))})
    if items:
        import gdgate
        res = gdgate.run_gate([(f"f{i}", *L.parse_cfg(d["rep"])) for i, d in enumerate(items)], threads=threads)
        for d, r in zip(items, res):
            d["gate"] = {k: r.get(k) for k in r if k != "nu"}
        ng = [(f"f{i}", *L.parse_cfg(d["rep"])) for i, d in enumerate(items) if d["gate"].get("verdict") == "NOT_GRADABLE"]
        if ng:
            if procs > 1:
                import multiprocessing as mp
                with mp.Pool(procs) as pool:
                    sl = pool.map(slice_one, ng, chunksize=1)
            else:
                sl = [slice_one(j) for j in ng]
            by = {o["id"]: o for o in sl}
            for i, d in enumerate(items):
                if f"f{i}" in by:
                    d["slice"] = by[f"f{i}"]
    rec = {"mode": argv[0], "arg": argv[1], "n_candidates": len(cands), "n_folds": folds, "n_classes": len(classes), "ranks": sorted(Counter(d["rank"] for d in items).items()),
           "verdicts": dict(Counter(d["gate"].get("verdict") for d in items)) if items else {},
           "slice_verdicts": dict(Counter(d["slice"]["verdict"] for d in items if "slice" in d)), "slice_replays_valid": sum(1 for d in items if d.get("slice", {}).get("replay_valid")),
           "items": items, "elapsed_s": round(time.time() - t0, 1)}
    for d in items:
        print(f"  rank {d['rank']} labels {d['labels'][:3]} (+{d['n_labels'] - min(3, d['n_labels'])}) jacobian rows {d['rows_with_a_jacobian_cell']}/{d['rank']} gate {d['gate'].get('verdict')} "
              f"jac/prodx cells {d['gate'].get('n_jacobian')}/{d['gate'].get('n_prodx')} slice {d.get('slice', {}).get('verdict')} {d.get('slice', {}).get('replay_valid')}", flush=True)
    print(json.dumps({k: v for k, v in rec.items() if k != "items"}))
    if out:
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        Path(out).write_text(json.dumps(rec, indent=1, default=str))
        print("wrote", out)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
