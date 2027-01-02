#!/usr/bin/env python3
"""gd_lv_tensor_gate.py: the grading gates on the tensor products of the new small configurations (Wave 3f).

  python3 gd_lv_tensor_gate.py n3 CLASSES_n3.json [--rank=7] [--out=..] [--threads=N] [--limit=N] [--slice-limit=N]
  python3 gd_lv_tensor_gate.py n4 CLASSES_n4.json [--rank=15] ...

n3: X a three-symbol class (symbols 0, 1, 2) of the given rank, tensored with the Koszul configuration K_3(d) in the
    symbols 3, 4, 5 for every sorted d in [1, 5]^3: six-symbol configurations of rank 8 rank(X).
n4: X a four-symbol class (symbols 0..3) tensored with K_2(d) in the symbols 4, 5: rank 4 rank(X).
Every product is checked to be a complete repeat-free multiplicity-free configuration ("in class"); products with
coinciding types are counted separately.  Then the C++ gate (src/gd_gate.cpp) gives the verdict no_P_term / gradable
/ NOT_GRADABLE, and the gate modulo unipotent gauge (lib/gdslice.py) is applied to NOT_GRADABLE representatives (at
most --slice-limit of them, one per (class, d) in input order).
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


def slice_one(job):
    """the gate modulo unipotent gauge on one configuration (worker for multiprocessing)"""
    import gdslice
    from gdsolve import System
    ident, rows, cols = job
    t1 = time.time()
    S = System(rows, cols)
    S.build_equations()
    sr = gdslice.sliced_gate(rows, cols, S)
    one = {"id": ident, "verdict": sr.get("verdict"), "n_vars": sr.get("n_vars"), "n_generators": sr.get("n_generators"), "n_peeled": sr.get("n_peeled"),
           "n_discarded": sr.get("n_discarded"), "n_forced_zero": sr.get("n_forced_zero"), "n_active": sr.get("n_active"), "scale": sr.get("scale"),
           "nu_min": sr.get("nu_min"), "nu_max": sr.get("nu_max"), "dead_P_equations": sr.get("dead_P_equations")}
    if sr.get("verdict") == "gradable_after_slice":
        rp = gdslice.verify_slice_certificate(rows, cols, gdslice.certificate(S, sr), S)
        one["replay_valid"] = bool(rp.get("steps_valid") and rp.get("grading_entries_valid") and rp.get("grading_violations") == 0 and rp.get("dead_P_equations") == 0)
    one["elapsed_s"] = round(time.time() - t1, 1)
    return one


def main(argv):
    if len(argv) < 2:
        print(__doc__)
        return 2
    mode, cls = argv[0], Path(argv[1])
    opt = lambda name, default: next((a.split("=", 1)[1] for a in argv if a.startswith(f"--{name}=")), default)  # noqa: E731
    rank = opt("rank", "7" if mode == "n3" else "15")
    out, threads = opt("out", None), int(opt("threads", "4"))
    limit, slice_limit = opt("limit", None), int(opt("slice-limit", "6"))
    items = json.loads(cls.read_text())["ranks"][rank]["items"]
    if limit:
        items = items[:int(limit)]
    nk = 3 if mode == "n3" else 2
    ksyms = (3, 4, 5) if mode == "n3" else (4, 5)
    dvecs = list(itertools.combinations_with_replacement(range(1, 6), nk))
    t0 = time.time()
    configs, meta, folded = [], [], 0
    for ci, d0 in enumerate(items):
        X = L.parse_cfg(d0["rep"])
        for d in dvecs:
            K = L.koszul_config(d, ksyms)
            rows, cols = L.tensor_config(X, K)
            if len(set(rows)) != len(rows) or len(set(cols)) != len(cols) or not L.is_configuration(rows, cols, range(6)):
                folded += 1
                continue
            configs.append((f"c{ci}_d{''.join(map(str, d))}", rows, cols))
            meta.append((ci, d))
    print(f"{len(items)} classes x {len(dvecs)} degree vectors: {len(configs)} in class, {folded} with coinciding types or repeats  [{time.time() - t0:.1f}s]", flush=True)
    import gdgate
    res = gdgate.run_gate(configs, threads=threads)
    verd = Counter(r.get("verdict") for r in res)
    by_d = {}
    for (ci, d), r in zip(meta, res):
        by_d.setdefault("".join(map(str, d)), Counter())[r.get("verdict")] += 1
    print("verdicts:", dict(verd), f"[{time.time() - t0:.1f}s]", flush=True)
    print("by degree vector:", {k: dict(v) for k, v in sorted(by_d.items())}, flush=True)
    rec = {"mode": mode, "source": cls.name, "factor_rank": int(rank), "product_rank": len(configs[0][1]) if configs else None, "n_classes": len(items), "n_degree_vectors": len(dvecs),
           "in_class": len(configs), "not_in_class": folded, "verdicts": dict(verd), "verdicts_by_degree_vector": {k: dict(v) for k, v in sorted(by_d.items())},
           "system_sizes": {k: [min(r.get(k, 0) for r in res), max(r.get(k, 0) for r in res)] for k in ("n_vars", "n_eqs", "n_terms", "n_jacobian", "n_prodx")} if res else {},
           "slice": [], "ids": [c[0] for c in configs], "verdict_list": [r.get("verdict") for r in res]}
    ng = [(c, r) for c, r in zip(configs, res) if r.get("verdict") == "NOT_GRADABLE"]
    if ng and slice_limit:
        if "--slice-all" not in argv:
            step = max(1, len(ng) // slice_limit)
            ng = ng[::step][:slice_limit]
        procs = int(opt("procs", "1"))
        jobs = [(ident, rows, cols) for (ident, rows, cols), r in ng]
        if procs > 1:
            import multiprocessing as mp
            with mp.Pool(procs) as pool:
                results = pool.map(slice_one, jobs, chunksize=4)
        else:
            results = [slice_one(j) for j in jobs]
        rec["slice"] = results
        sv = Counter(o["verdict"] for o in results)
        rec["slice_verdicts"] = dict(sv)
        rec["slice_replays_valid"] = sum(1 for o in results if o.get("replay_valid"))
        rec["slice_stats"] = {k: [min(o.get(k) or 0 for o in results), max(o.get(k) or 0 for o in results)] for k in ("n_vars", "n_generators", "n_peeled", "n_forced_zero", "n_active", "nu_min", "nu_max", "scale")}
        print("slice verdicts:", dict(sv), "replays valid:", rec["slice_replays_valid"], "of", len(results), rec["slice_stats"], f"[{time.time() - t0:.1f}s]", flush=True)
        for o in results:
            if o["verdict"] != "gradable_after_slice":
                print("  NOT RESOLVED:", json.dumps(o, default=str)[:300], flush=True)
    rec["elapsed_s"] = round(time.time() - t0, 1)
    if out:
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        Path(out).write_text(json.dumps(rec, indent=1, default=str))
        print("wrote", out)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
