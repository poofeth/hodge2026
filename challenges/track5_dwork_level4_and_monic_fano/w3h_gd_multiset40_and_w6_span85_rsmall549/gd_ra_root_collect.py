#!/usr/bin/env python3
"""gd_ra_root_collect.py: digest of the generic searches from the 210 ROOT seeds in six symbols (Wave 3g): for every
rank bound the node total and the classes of the configurations found, identified with the Koszul configurations
K(d), the folded 4-cycle of Wave 3f (data/gd_lv_rank32.json) and the stored classes of rank 40.  Writes
data/gd_w3g_ra_roots.json.

  python3 gd_ra_root_collect.py [RMAX ...]
"""
from __future__ import annotations

import hashlib
import itertools
import json
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
import gdrep as G  # noqa: E402


def known_classes():
    kn = {}
    for d in itertools.combinations_with_replacement(range(1, 6), 6):
        rows, cols = G.koszul_config(d)
        if len(set(rows)) < 32:
            continue
        kn.setdefault(G.canonical_form(rows, cols, use_dual=False), "K(" + ",".join(map(str, d)) + ")")
    for f, name in (("gd_lv_rank32.json", "fold of C_4 (x) K_4(3^4)"), ("gd_lv_rank40.json", "rank-40 fold")):
        p = HERE / "data" / f
        if p.exists():
            for i, s in enumerate(x for x in json.dumps(json.loads(p.read_text())).split('"') if x.startswith("CFG ")):
                rows, cols = G.parse_cfg(s)
                kn.setdefault(G.canonical_form(rows, cols, use_dual=False), f"{name} #{i}")
                dr, dc = G.dual(rows, cols)
                kn.setdefault(G.canonical_form(dr, dc, use_dual=False), f"{name} #{i} (dual)")
    rows, cols = G.koszul_config((3,) * 6)
    kn[G.canonical_form(sorted(set(rows)), sorted(set(cols)), use_dual=False)] = "biplane"
    # images under the shift and the transposition (lib/gdrep.dual, lib/gdrep.negate)
    for f, name in (("gd_lv_rank32.json", "fold of C_4 (x) K_4(3^4)"), ("gd_lv_rank40.json", "rank-40 fold")):
        p = HERE / "data" / f
        if p.exists():
            for i, s in enumerate(x for x in json.dumps(json.loads(p.read_text())).split('"') if x.startswith("CFG ")):
                rows, cols = G.parse_cfg(s)
                nr, nc = G.negate(rows, cols)
                kn.setdefault(G.canonical_form(nr, nc, use_dual=False), f"{name} #{i} (transpose)")
                dr, dc = G.dual(nr, nc)
                kn.setdefault(G.canonical_form(dr, dc, use_dual=False), f"{name} #{i} (transpose, dual)")
    return kn


def one(path, kn):
    res, cfgs, summary = [], [], None
    for line in path.read_text().splitlines():
        if line.startswith("RESULT"):
            res.append(dict(x.split("=", 1) for x in line.split()[1:]))
        elif line.startswith("SEEDCFG"):
            cfgs.append((line.split()[1], line[line.index(" CFG ") + 1:]))
        elif line.startswith("SUMMARY"):
            summary = {k: int(v) for k, v in (x.split("=", 1) for x in line.split()[1:])}
    classes = {}
    for sid, c in cfgs:
        rows, cols = G.parse_cfg(c)
        assert G.is_ra_configuration(rows, cols) and len(set(rows)) == len(rows) and len(set(cols)) == len(cols)
        k = G.canonical_form(rows, cols, use_dual=False)
        e = classes.setdefault(k, {"rank": len(rows), "count": 0, "name": kn.get(k, "UNKNOWN"), "repeats": bool(G.repeats(rows, cols)), "rep": c, "seeds": []})
        e["count"] += 1
        e["seeds"].append(sid)
    by = Counter((e["rank"], e["name"].split(" #")[0] if not e["name"].startswith("K(") else ("K(d) with repeat" if e["repeats"] else "K(d)")) for e in classes.values())
    digest = hashlib.sha256("\n".join(sorted(f"{r['id']} {r['nodes']} {r['found']} {r['capped']}" for r in res)).encode()).hexdigest()
    return {"complete": summary is not None and summary["seeds"] == len(res) == 210, "seeds": len(res), "nodes": sum(int(r["nodes"]) for r in res), "capped": sum(int(r["capped"]) for r in res),
            "raw_found": len(cfgs), "raw_by_rank": dict(sorted(Counter(int(c.split()[1]) for _, c in cfgs).items())), "n_classes": len(classes),
            "classes_by_kind": sorted([list(k) + [v] for k, v in by.items()], key=str), "unknown": [e["rep"] for e in classes.values() if e["name"] == "UNKNOWN"],
            "class_names": sorted(e["name"] for e in classes.values()), "results_sha256": digest,
            "class_reps": sorted([e["name"], e["rank"], e["rep"]] for e in classes.values()),
            "n_classes_full_symmetry": len({G.canonical_form_full(*G.parse_cfg(e["rep"])) for e in classes.values()}),
            "all_connected": all(G.is_connected(*G.parse_cfg(e["rep"])) for e in classes.values()),
            "nodes_by_seed": {r["id"]: int(r["nodes"]) for r in res} if len(res) <= 210 else None}


def main(argv):
    out = HERE / "data" / "gd_w3g_ra_roots.json"
    rec = json.loads(out.read_text()) if out.exists() else {}
    kn = known_classes()
    print("known classes:", len(kn), "of which K(d):", sum(1 for v in kn.values() if v.startswith("K(")))
    for r in ([int(x) for x in argv] or [16, 22, 24, 26, 28, 30, 31, 32, 33, 34, 35, 36]):
        p = HERE / "logs" / "ra" / f"root_n6_r{r}.log"
        if p.exists() and "SUMMARY" in p.read_text()[-400:]:
            rec[str(r)] = one(p, kn)
            print(r, json.dumps({k: v for k, v in rec[str(r)].items() if k not in ("nodes_by_seed", "class_names", "class_reps")})[:700])
    out.write_text(json.dumps(rec, indent=0))
    print("wrote", out)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
