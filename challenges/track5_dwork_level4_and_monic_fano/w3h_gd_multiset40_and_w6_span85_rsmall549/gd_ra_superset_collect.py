#!/usr/bin/env python3
"""gd_ra_superset_collect.py: digest of the superset runs of the generic RA enumerator (Wave 3g): the seeds are
"a class found by the root seeds at rank bound 32, plus one further generator joined to it by a power cell"
(gd_ra_seeds.py supersetfile).  Adds the entry "supersets" to data/gd_w3g_ra_roots.json.

  python3 gd_ra_superset_collect.py RMAX [RMAX ...]
"""
from __future__ import annotations

import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
import gdrep as G  # noqa: E402
from gd_ra_root_collect import known_classes  # noqa: E402


def main(argv):
    out = HERE / "data" / "gd_w3g_ra_roots.json"
    rec = json.loads(out.read_text())
    reps = rec["32"]["class_reps"]
    kn = known_classes()
    sup = rec.setdefault("supersets", {})
    for r in argv:
        p = HERE / "logs" / "ra" / f"supersetfile_r{r}.log"
        if not p.exists():
            continue
        res, classes, summary = [], {}, None
        for line in p.read_text().splitlines():
            if line.startswith("RESULT"):
                res.append(dict(x.split("=") for x in line.split()[1:]))
            elif line.startswith("SEEDCFG"):
                sid = line.split()[1]
                rows, cols = G.parse_cfg(line)
                assert G.is_ra_configuration(rows, cols) and len(set(rows)) == len(rows)
                k = G.canonical_form(rows, cols, use_dual=False)
                e = classes.setdefault(k, {"rank": len(rows), "name": kn.get(k, "UNKNOWN"), "count": 0, "from": Counter(), "rep": G.cfg_line(rows, cols)})
                e["count"] += 1
                e["from"][reps[int(sid.split("_")[0][1:])][0]] += 1
            elif line.startswith("SUMMARY"):
                summary = {k: int(v) for k, v in (x.split("=") for x in line.split()[1:])}
        digest = hashlib.sha256("\n".join(sorted(f"{x['id']} {x['nodes']} {x['found']} {x['capped']}" for x in res)).encode()).hexdigest()
        sup[str(r)] = {"complete": summary is not None and summary["seeds"] == len(res), "seeds": len(res), "nodes": sum(int(x["nodes"]) for x in res),
                       "capped": sum(int(x["capped"]) for x in res), "raw_found": sum(e["count"] for e in classes.values()),
                       "classes": sorted([e["name"], e["rank"], e["count"], dict(e["from"])] for e in classes.values()),
                       "unknown": [e["rep"] for e in classes.values() if e["name"] == "UNKNOWN"], "results_sha256": digest}
        print(r, json.dumps(sup[str(r)])[:900])
    out.write_text(json.dumps(rec, indent=0))
    print("wrote", out)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
