#!/usr/bin/env python3
"""gd_lv_collect.py: collects the record of Wave 3f Task 1 (enumeration part) into data/ (run in the directory that
holds the logs, normally a folder of the validation workspace; nothing in this script names a host).

  python3 gd_lv_collect.py [--w3e-n5=DIR] [--r26=LOG]

  logs/rec/*.log                    -> logs/rec/digests/*.json (re-digested) -> data/gd_lv_enum.json
  DIR/n5_msets_r{17..20}_branch2.log (the Wave 3e plain five-symbol logs)   -> digests named w3e_n5_...
  LOG (the brute-force rank-26 log of the Wave 3e job, if it exists)        -> digest msets_r26_b2_maxd1.log
  logs/s12_r*_lock*.log, logs/s14_*.log, logs/s15_*.log                    -> data/gd_lv_seeded.json
  all SEEDCFG lines of the seeded logs                                      -> logs/seeded_found.txt
"""
from __future__ import annotations

import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gd_lv_ingest as ING  # noqa: E402


def main(argv):
    opt = lambda name: next((a.split("=", 1)[1] for a in argv if a.startswith(f"--{name}=")), None)  # noqa: E731
    recs = {}
    for p in sorted((HERE / "logs" / "rec").glob("*.log")):
        if p.stat().st_size == 0:
            continue
        r = ING.digest(p)
        if r["summary"] is None:
            continue
        recs[r["log"]] = r
    if opt("w3e-n5"):
        for r in (17, 18, 19, 20):
            p = Path(opt("w3e-n5")) / f"n5_msets_r{r}_branch2.log"
            if p.exists():
                d = ING.digest(p)
                d["log"] = "w3e_" + d["log"]
                recs[d["log"]] = d
    if opt("r26") and Path(opt("r26")).exists() and Path(opt("r26")).stat().st_size > 0:
        d = ING.digest(opt("r26"))
        if d["summary"] is not None:
            recs[d["log"]] = d
    (HERE / "data").mkdir(exist_ok=True)
    (HERE / "data" / "gd_lv_enum.json").write_text(json.dumps({"digests": recs}, indent=1))
    print(f"gd_lv_enum.json: {len(recs)} digests")
    # seeded runs
    runs, found_lines = [], []
    for p in sorted((HERE / "logs").glob("s1*_r*.log")):
        text = p.read_text()
        summ = None
        per_seed = []
        cfg = []
        for line in text.splitlines():
            if line.startswith("SUMMARY"):
                summ = ING.kv_line(line)
            elif line.startswith("SEEDRESULT"):
                per_seed.append(ING.kv_line(line))
            elif line.startswith("SEEDCFG"):
                cfg.append(line)
        if summ is None:
            print("incomplete seeded log skipped:", p.name)
            continue
        m = re.match(r"s(\d+)_r(\d+)_(lock|free)", p.stem)
        found_lines += cfg
        runs.append({"name": re.sub(r"_(full|cap)$", "", p.stem), "log": p.name, "log_sha256": hashlib.sha256(p.read_bytes()).hexdigest(), "seed_rank": int(m.group(1)), "rmax": int(m.group(2)),
                     "lock": m.group(3) == "lock", "n_seeds": summ["seeds"], "nodes": summ["nodes"], "found": summ["found"], "capped": summ["capped"], "maxnodes": summ["maxnodes"], "levels": summ["levels"],
                     "t415": summ["t415"], "threads": summ["threads"], "wall_s": summ["wall_s"],
                     "found_by_rank": {str(k): v for k, v in sorted(Counter(int(x.split()[3]) for x in cfg).items())},
                     "seeds_with_completions": sorted(s["id"] for s in per_seed if s.get("found", 0)), "max_nodes_of_a_seed": max((s["nodes"] for s in per_seed), default=0),
                     "capped_seeds": sorted(s["id"] for s in per_seed if s.get("capped", 0))})
    # keep the complete run when both a partial and a full log of the same name exist
    best = {}
    for r in runs:
        if r["name"] not in best or r["log"].endswith("_full.log"):
            best[r["name"]] = r
    (HERE / "data" / "gd_lv_seeded.json").write_text(json.dumps({"runs": sorted(best.values(), key=lambda r: (r["seed_rank"], r["rmax"]))}, indent=1))
    (HERE / "logs" / "seeded_found.txt").write_text("\n".join(sorted(set(found_lines))) + ("\n" if found_lines else ""))
    print(f"gd_lv_seeded.json: {len(best)} runs; seeded_found.txt: {len(set(found_lines))} lines")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
