#!/usr/bin/env python3
"""gd_lv_gate.py: classes and grading gates for six-symbol configurations found by the seeded searches (Wave 3f).

  python3 gd_lv_gate.py FILE [--out=data/x.json] [--threads=N] [--no-slice] [--limit=N]

FILE holds lines containing 'CFG r R .. C ..' (for instance the SEEDCFG lines of a lvseeds log).  The script
 1. re-verifies every configuration from the definitions (complete, repeat-free, multiplicity-free in six symbols;
    Theorem 18 for all fifteen pairs), and groups them into classes under S_6, translations and duality;
 2. for one representative per class: census of cells (power cells by degree, Jacobian and prodx cells), level
    profiles, cycle types, row defects;
 3. the C++ gate of Wave 3e (src/gd_gate.cpp, integer certificate verified term by term): verdicts incomplete,
    no_P_term, gradable, NOT_GRADABLE;
 4. for NOT_GRADABLE: the gate modulo unipotent gauge of Wave 3e (lib/gdslice.py, Theorem 14): verdicts
    gradable_after_slice, sliced_no_P_term, NOT_GRADABLE_after_slice; the certificate is replayed.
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


def describe6(rows, cols):
    syms = tuple(range(6))
    rl, cl = L.links(rows, cols, syms)
    t = L.check_theorem18(rows, cols, syms)
    cyc = {f"{u}{v}": sorted(Counter(L.cycle_type(rows, cols, u, v, (rl, cl))).items()) for u, v in itertools.combinations(syms, 2)}
    lcm = L.row_cycle_lengths(rows, cols, syms, (rl, cl))
    return {"rank": len(rows), "theorem18_ok": bool(t["ok"]), "level_profiles": sorted((list(k), v) for k, v in Counter(t["profiles"].values()).items()),
            "long_pairs": {k: v for k, v in cyc.items() if any(x > 2 for x, _ in v)},
            "degree_census": sorted(Counter(rl[R][u][1] for R in rows for u in syms).items()),
            "degree_census_by_symbol": {str(u): sorted(Counter(rl[R][u][1] for R in rows).items()) for u in syms},
            "row_defects": sorted(Counter(sum(1 for x in lcm[R].values() if x > 2) for R in rows).items()),
            "n_components": len(L.components(rows, cols, syms))}


def main(argv):
    if not argv:
        print(__doc__)
        return 2
    src = Path(argv[0])
    out = next((a.split("=", 1)[1] for a in argv if a.startswith("--out=")), None)
    threads = next((int(a.split("=", 1)[1]) for a in argv if a.startswith("--threads=")), 4)
    limit = next((int(a.split("=", 1)[1]) for a in argv if a.startswith("--limit=")), None)
    do_slice = "--no-slice" not in argv
    t0 = time.time()
    classes, n_in = {}, 0
    for line in src.read_text().splitlines():
        if line.startswith("CFG "):
            cfg = line
        elif " CFG " in line:
            cfg = line[line.index(" CFG ") + 1:]
        else:
            continue
        rows, cols = L.parse_cfg(cfg)
        n_in += 1
        assert L.is_configuration(rows, cols, range(6)), "not a complete repeat-free configuration"
        key = L.canonical_form(rows, cols, range(6), use_dual=True)
        classes.setdefault(key, {"raw": 0, "rep": L.cfg_line(rows, cols)})["raw"] += 1
    print(f"{n_in} configurations, {len(classes)} classes under S_6, translations and duality  [{time.time() - t0:.1f}s]", flush=True)
    items = []
    for key, v in sorted(classes.items()):
        rows, cols = L.parse_cfg(v["rep"])
        d = describe6(rows, cols)
        d.update({"raw": v["raw"], "rep": v["rep"]})
        items.append(d)
    if limit:
        items = items[:limit]
    import gdgate
    res = gdgate.run_gate([(f"c{i}", *L.parse_cfg(d["rep"])) for i, d in enumerate(items)], threads=threads)
    for d, r in zip(items, res):
        d["gate"] = {k: r.get(k) for k in r if k not in ("nu",)}
        print(f"class rank {d['rank']} raw {d['raw']}: gate {r.get('verdict')} | profiles {d['level_profiles']} | degrees {d['degree_census']} | {json.dumps({k: r.get(k) for k in list(r)[:14]})[:400]}", flush=True)
    if do_slice:
        import gdslice
        from gdsolve import System
        for d in items:
            if d["gate"].get("verdict") != "NOT_GRADABLE":
                continue
            rows, cols = L.parse_cfg(d["rep"])
            t1 = time.time()
            S = System(rows, cols)
            S.build_equations()
            r = gdslice.sliced_gate(rows, cols, S)
            rec = {k: r.get(k) for k in ("verdict", "n_vars", "n_generators", "n_peeled", "n_discarded", "n_unpeeled", "n_forced_zero", "n_active", "dead_P_equations", "scale", "nu_min", "nu_max", "verify_violations")}
            if r.get("verdict") == "gradable_after_slice":
                cert = gdslice.certificate(S, r)
                rec["certificate_replay"] = gdslice.verify_slice_certificate(rows, cols, cert, S)
                d["slice_certificate"] = cert
            rec["elapsed_s"] = round(time.time() - t1, 1)
            d["slice"] = rec
            print(f"  slice: {json.dumps({k: v for k, v in rec.items() if not isinstance(v, dict)})[:500]}", flush=True)
    rec = {"source": src.name, "n_configurations": n_in, "n_classes": len(classes), "verdicts": dict(Counter(d["gate"].get("verdict") for d in items)),
           "slice_verdicts": dict(Counter(d["slice"]["verdict"] for d in items if "slice" in d)), "items": items, "elapsed_s": round(time.time() - t0, 1)}
    print(json.dumps({k: v for k, v in rec.items() if k != "items"}))
    if out:
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        Path(out).write_text(json.dumps(rec, indent=1, default=str))
        print("wrote", out)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
