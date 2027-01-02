#!/usr/bin/env python3
"""gd_ms_collect.py: digests of the enumerator runs of Wave 3h (Task 1) into data/gd_w3h_ms_runs.json.

Every log logs/ra/<name>.log of src/gd_ms_enum.cpp (or of the Wave 3g binary src/gd_ra_enum.cpp for the node
cross-checks in logs/node_w3g/) is digested: completeness (SUMMARY line, every seed reported, no node cap), node
total, heaviest seed, the configurations found with their classes under S_6 x translations (with multiplicity), the
recognition of the known classes (biplane, doubled biplane, K(d), the rank-32 folds of Wave 3f), and a sha256 of
the sorted RESULT lines (the node counts are deterministic and reproducible across machines).

  python3 gd_ms_collect.py [--only=name1,name2]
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
import gdmulti as MU  # noqa: E402

RUNS = {
    # name: (path, nsym, kind)
    "double_n2_r4": ("logs/ra/double_n2_r4.log", 2, "double"), "double_n2_r4_nolev": ("logs/ra/double_n2_r4_nolev.log", 2, "double"),
    "double_n3_r8": ("logs/ra/double_n3_r8.log", 3, "double"), "double_n3_r8_nolev": ("logs/ra/double_n3_r8_nolev.log", 3, "double"),
    "double_n4_r16": ("logs/ra/double_n4_r16.log", 4, "double"),
    "double_n6_r32": ("logs/ra/double_n6_r32.log", 6, "double"), "double_n6_r36": ("logs/ra/double_n6_r36.log", 6, "double"),
    "double_n6_r38": ("logs/ra/double_n6_r38.log", 6, "double"), "double_n6_r40": ("logs/ra/double_n6_r40.log", 6, "double"),
    "msuperset_dbl_r40": ("logs/ra/msuperset_dbl_r40.log", 6, "superset"),
    "repeat_n6_r32_set_dbl": ("logs/ra/repeat_n6_r32_set_dbl.log", 6, "repeat"), "repeat_n6_r35_set_dbl": ("logs/ra/repeat_n6_r35_set_dbl.log", 6, "repeat"),
    "repeat_n6_r36_set_dbl": ("logs/ra/repeat_n6_r36_set_dbl.log", 6, "repeat"), "repeat_n6_r37_set_dbl": ("logs/ra/repeat_n6_r37_set_dbl.log", 6, "repeat"),
    "repeat_n6_r38_set_dbl": ("logs/ra/repeat_n6_r38_set_dbl.log", 6, "repeat"), "repeat_n6_r39_set_dbl": ("logs/ra/repeat_n6_r39_set_dbl.log", 6, "repeat"),
    "repeat_n6_r40_set_dbl": ("logs/ra/repeat_n6_r40_set_dbl.log", 6, "repeat"), "repeat_n6_r41_set_dbl": ("logs/ra/repeat_n6_r41_set_dbl.log", 6, "repeat"),
    "repeat_n6_r42_set_dbl": ("logs/ra/repeat_n6_r42_set_dbl.log", 6, "repeat"), "superset_repeat_r42": ("logs/ra/superset_repeat_r42.log", 6, "superset"),
    "root_n6_r32_inclass": ("logs/ra/root_n6_r32_inclass.log", 6, "inclass"), "root_n6_r36_inclass": ("logs/ra/root_n6_r36_inclass.log", 6, "inclass"),
    "root_n6_r40_inclass": ("logs/ra/root_n6_r40_inclass.log", 6, "inclass"), "root_n6_r41_inclass": ("logs/ra/root_n6_r41_inclass.log", 6, "inclass"),
    "root_n6_r42_inclass": ("logs/ra/root_n6_r42_inclass.log", 6, "inclass"), "root_n6_r43_inclass": ("logs/ra/root_n6_r43_inclass.log", 6, "inclass"),
    "root_n6_r44_inclass": ("logs/ra/root_n6_r44_inclass.log", 6, "inclass"), "superset_inclass_r44": ("logs/ra/superset_inclass_r44.log", 6, "superset"),
    "w3g_nofloor_repeat_n6_r39": ("logs/node_w3g/repeat_n6_r39_nofloor.log", 6, "repeat"), "w3g_nofloor_root_n6_r38": ("logs/node_w3g/root_n6_r38_nofloor.log", 6, "root"),
}


def known_classes():
    kn = {}
    for d in itertools.combinations_with_replacement(range(1, 6), 6):
        rows, cols = G.koszul_config(d)
        rs, cs = sorted(set(rows)), sorted(set(cols))
        if len(rs) == 32:
            kn.setdefault(MU.canonical_form(rs, cs), "K(" + ",".join(map(str, d)) + ")")
    kn[MU.canonical_form(*MU.biplane())] = "biplane"
    kn[MU.canonical_form(*MU.doubled_biplane())] = "doubled biplane"
    for f, name in (("gd_lv_rank32.json", "fold of C_4 (x) K_4(3^4)"), ("gd_lv_rank40.json", "rank-40 fold")):
        p = HERE / "data" / f
        if p.exists():
            for i, s in enumerate(x for x in json.dumps(json.loads(p.read_text())).split('"') if x.startswith("CFG ")):
                rows, cols = G.parse_cfg(s)
                for tag, (rr, cc) in (("", (rows, cols)), (" (shift)", G.dual(rows, cols)), (" (transpose)", G.negate(rows, cols)), (" (shift, transpose)", G.dual(*G.negate(rows, cols)))):
                    kn.setdefault(MU.canonical_form(rr, cc), f"{name} #{i}{tag}")
    return kn


def digest(path, ns, kn):
    res, cfgs, summary = [], [], None
    for line in Path(path).read_text().splitlines():
        if line.startswith("RESULT"):
            res.append(dict(x.split("=", 1) for x in line.split()[1:]))
        elif line.startswith("SEEDCFG"):
            cfgs.append((line.split()[1], G.parse_cfg(line)))
        elif line.startswith("SUMMARY"):
            summary = dict(x.split("=", 1) for x in line.split()[1:])
    syms = range(ns)
    classes = {}
    for sid, (rows, cols) in cfgs:
        assert G.is_ra_configuration(rows, cols, syms), f"{path}: not an RA-configuration from seed {sid}"
        key = MU.canonical_form(rows, cols, syms)
        e = classes.setdefault(key, {"rank": len(rows), "count": 0, "max_mult": MU.max_mult(rows, cols), "repeats": len(MU.repeats(rows, cols, syms)),
                                     "name": kn.get(key, "") if ns == 6 else "", "rep": MU.cfg_line(rows, cols), "seeds": set()})
        e["count"] += 1
        e["seeds"].add(sid)
    sha = hashlib.sha256("\n".join(sorted(f"{r['id']} {r['nodes']} {r['found']} {r['capped']}" for r in res)).encode()).hexdigest()
    names = Counter(e["name"] or "UNKNOWN" for e in classes.values())
    return {"file": str(path.relative_to(HERE)), "complete": summary is not None and int(summary["seeds"]) == len(res) and sum(int(r["capped"]) for r in res) == 0,
            "seeds": len(res), "nodes": sum(int(r["nodes"]) for r in res), "capped": sum(int(r["capped"]) for r in res),
            "heaviest": max(((int(r["nodes"]), r["id"]) for r in res), default=None), "options": summary,
            "raw_found": len(cfgs), "raw_by_rank": dict(sorted(Counter(len(r) for _, (r, _c) in cfgs).items())),
            "n_classes": len(classes), "classes_by_rank": dict(sorted(Counter(e["rank"] for e in classes.values()).items())),
            "classes_with_double_by_rank": dict(sorted(Counter(e["rank"] for e in classes.values() if e["max_mult"] >= 2).items())),
            "classes_with_repeat_by_rank": dict(sorted(Counter(e["rank"] for e in classes.values() if e["repeats"]).items())),
            "names": dict(sorted(names.items())), "unknown_reps": [e["rep"] for e in classes.values() if not e["name"]][:50],
            "class_reps": sorted([e["name"], e["rank"], e["max_mult"], e["count"], e["rep"]] for e in classes.values()) if ns == 6 else None,
            "results_sha256": sha}


def main(argv):
    only = next((a.split("=", 1)[1].split(",") for a in argv if a.startswith("--only=")), None)
    out = HERE / "data" / "gd_w3h_ms_runs.json"
    rec = json.loads(out.read_text()) if out.exists() else {}
    kn = known_classes()
    for name, (rel, ns, kind) in RUNS.items():
        if only and name not in only:
            continue
        p = HERE / rel
        if not p.exists() or "SUMMARY" not in p.read_text()[-600:]:
            continue
        d = digest(p, ns, kn)
        d["kind"] = kind
        d["nsym"] = ns
        rec[name] = d
        print(name, json.dumps({k: v for k, v in d.items() if k not in ("class_reps", "unknown_reps", "options", "file")}))
    out.write_text(json.dumps(rec, indent=0))
    print("wrote", out, len(rec), "runs")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
