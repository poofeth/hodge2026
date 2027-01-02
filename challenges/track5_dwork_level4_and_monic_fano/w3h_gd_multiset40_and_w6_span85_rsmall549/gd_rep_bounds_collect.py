#!/usr/bin/env python3
"""gd_rep_bounds_collect.py: digest of the generic repeat searches above rank 32 (Wave 3g, Task 1a): for every rank
bound the main run from the 1260 repeat seeds and the run from the superset seeds (a class of rank 32 plus one
further generator joined by a power cell).  Writes data/gd_w3g_rep_bounds.json.

  python3 gd_rep_bounds_collect.py [RMAX ...]
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
import gdrep as G  # noqa: E402


def one(path):
    if not path.exists():
        return None
    res, cfgs, summary = [], [], None
    for line in path.read_text().splitlines():
        if line.startswith("RESULT"):
            res.append(dict(x.split("=", 1) for x in line.split()[1:]))
        elif line.startswith("SEEDCFG"):
            cfgs.append((line.split()[1], line[line.index(" CFG ") + 1:]))
        elif line.startswith("SUMMARY"):
            summary = {k: int(v) for k, v in (x.split("=", 1) for x in line.split()[1:])}
    kos = {x: G.canonical_form(*G.koszul_config((x, 3, 3, 3, 3, 3)), use_dual=False) for x in (1, 2)}
    names = []
    for sid, c in cfgs:
        rows, cols = G.parse_cfg(c)
        assert G.is_ra_configuration(rows, cols) and len(set(rows)) == len(rows) and len(set(cols)) == len(cols)
        k = G.canonical_form(rows, cols, use_dual=False)
        names.append([sid, len(rows), "K(1,3^5)" if k == kos[1] else ("K(2,3^5)" if k == kos[2] else "OTHER")])
    digest = hashlib.sha256("\n".join(sorted(f"{r['id']} {r['nodes']} {r['found']} {r['capped']}" for r in res)).encode()).hexdigest()
    return {"complete": summary is not None and summary["seeds"] == len(res), "seeds": len(res), "nodes": sum(int(r["nodes"]) for r in res),
            "capped": sum(int(r["capped"]) for r in res), "found": names, "heaviest": max(((int(r["nodes"]), r["id"]) for r in res), default=None),
            "results_sha256": digest, "options": summary and {k: summary[k] for k in ("levels", "nested", "fault")}}


def main(argv):
    out = HERE / "data" / "gd_w3g_rep_bounds.json"
    rec = json.loads(out.read_text()) if out.exists() else {}
    for r in ([int(x) for x in argv] or [35, 36]):
        d = {"main": one(HERE / "logs" / "ra" / f"repeat_n6_r{r}.log"), "superset": one(HERE / "logs" / "ra" / f"superset_r{r}.log")}
        if d["main"] or d["superset"]:
            rec[str(r)] = d
            print(r, json.dumps(d)[:600])
    out.write_text(json.dumps(rec, indent=0))
    print("wrote", out)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
