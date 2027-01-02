#!/usr/bin/env python3
"""gd_w3h_window_classes.py: one representative per class (S_6 x translations, with multiplicity) of every
configuration found by the six-symbol enumerator runs digested in data/gd_w3h_ms_runs.json (Wave 3h), written as
CFG lines to data/gd_w3h_window_classes.cfg, with a JSON index of the runs each class was found in.

  python3 gd_w3h_window_classes.py
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
import gdrep as G  # noqa: E402
import gdmulti as MU  # noqa: E402

runs = json.loads((HERE / "data" / "gd_w3h_ms_runs.json").read_text())
classes = {}
for name, d in runs.items():
    if d.get("nsym") != 6 or not d.get("class_reps"):
        continue
    for cname, rank, mm, count, rep in d["class_reps"]:
        rows, cols = G.parse_cfg(rep)
        key = MU.canonical_form(rows, cols)
        e = classes.setdefault(key, {"rank": rank, "max_mult": mm, "name": cname, "rep": rep, "runs": []})
        e["runs"].append(name)
items = sorted(classes.values(), key=lambda e: (e["rank"], e["max_mult"], e["name"], e["rep"]))
(HERE / "data" / "gd_w3h_window_classes.cfg").write_text("\n".join(e["rep"] for e in items) + "\n")
(HERE / "data" / "gd_w3h_window_classes.json").write_text(json.dumps([{k: v for k, v in e.items() if k != "rep"} for e in items], indent=0))
from collections import Counter
print(len(items), "classes;", dict(Counter(e["rank"] for e in items)), "; unnamed:", sum(1 for e in items if not e["name"]))
