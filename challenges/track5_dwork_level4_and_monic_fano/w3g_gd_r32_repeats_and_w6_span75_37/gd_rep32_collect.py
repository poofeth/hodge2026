#!/usr/bin/env python3
"""gd_rep32_collect.py: assembles data/gd_w3g_ra_controls.json from the logs of the generic RA enumerator
(src/gd_ra_enum.cpp) and of the three-symbol structured search (Wave 3g, Task 1a).  Run it where the logs are
(logs/ra/*.log, logs/rep_struct_n3.json); the record keeps counts, node totals, hashes and a sample, not the logs.

  python3 gd_rep32_collect.py [--out=data/gd_w3g_ra_controls.json]
"""
from __future__ import annotations

import hashlib
import json
import random
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
sys.path.insert(0, str(HERE))
import gdrep as G  # noqa: E402
from gd_ra_seeds import canonical_form_n, digest  # noqa: E402


def keyhash(keys):
    return hashlib.sha256("\n".join(sorted(json.dumps(k) for k in keys)).encode()).hexdigest()


def summary_of(log):
    p = HERE / "logs" / "ra" / log
    if not p.exists():
        return None
    last = [ln for ln in p.read_text().splitlines() if ln.startswith("SUMMARY")]
    res = [ln for ln in p.read_text().splitlines() if ln.startswith("RESULT")]
    d = dict(x.split("=") for x in last[-1].split()[1:]) if last else {}
    return {"complete": bool(last), "n_results": len(res), **{k: int(v) for k, v in d.items()}}


def main(argv):
    out = next((Path(x.split("=", 1)[1]) for x in argv if x.startswith("--out=")), HERE / "data" / "gd_w3g_ra_controls.json")
    rec = {"root_runs": {}, "repeat_runs": {}}
    for ns, rmax in ((2, 3), (3, 7), (3, 8), (4, 8), (4, 12)):
        log = HERE / "logs" / "ra" / f"root_n{ns}_r{rmax}.log"
        if log.exists():
            d = digest(log, ns)
            rec["root_runs"][f"n{ns}_r{rmax}"] = {k: d[k] for k in ("n_seeds", "nodes", "capped", "raw_by_rank", "distinct_raw", "classes_by_rank", "classes_with_repeats_by_rank")}
    for ns, rmax in ((2, 3), (3, 7), (4, 15), (5, 31), (2, 4), (3, 8)):
        s = summary_of(f"repeat_n{ns}_r{rmax}.log")
        if s:
            rec["repeat_runs"][f"n{ns}_r{rmax}"] = s
    # three symbols, rank 8: structured search against the generic enumerator with repeat seeds
    st = HERE / "logs" / "rep_struct_n3.json"
    ge = HERE / "logs" / "ra" / "repeat_n3_r8.log"
    if st.exists() and ge.exists():
        sd = json.loads(st.read_text())
        A = set()
        for c in sd["configs"]:
            rows, cols = G.parse_cfg(c["cfg"])
            A.add(canonical_form_n(rows, cols, 3))
        B, reps = set(), {}
        for line in ge.read_text().splitlines():
            if line.startswith("SEEDCFG"):
                rows, cols = G.parse_cfg(line)
                k = canonical_form_n(rows, cols, 3)
                B.add(k)
                reps.setdefault(k, G.cfg_line(rows, cols))
        rng = random.Random(20270101)
        sample = rng.sample(sorted(reps.values()), 300)
        rec["three_symbols_rank8"] = {"structured_raw": len(sd["configs"]), "structured_classes": len(A), "structured_total": sd["total"], "structured_fibre_types": sd["fibre_types"],
                                      "structured_per_case_found": {str(c["case"]): c["found"] for c in sd["per_case"]},
                                      "structured_per_case_stats": {str(c["case"]): c["stats"] for c in sd["per_case"]},
                                      "generic_classes": len(B), "generic_summary": summary_of("repeat_n3_r8.log"), "equal": A == B,
                                      "structured_hash": keyhash(A), "generic_hash": keyhash(B), "sample_classes": sample}
    pp = HERE / "logs" / "ra" / "repeat_n6_r32_plain_partial.log"
    if pp.exists():
        res = [dict(x.split("=") for x in ln.split()[1:]) for ln in pp.read_text().splitlines() if ln.startswith("RESULT")]
        rec["rank32_generic_without_nested_rule_partial"] = {"seeds_done": len(res), "of": 1260, "nodes": sum(int(r["nodes"]) for r in res), "found": sum(int(r["found"]) for r in res),
                                                             "found_seeds": sorted(r["id"] for r in res if int(r["found"])),
                                                             "nodes_by_seed_sample": {r["id"]: int(r["nodes"]) for r in res if r["id"] in ("rep_13_33333", "rep_12_12345", "rep_15_11111", "rep_23_33333", "rep_12_55555")}}
    p4 = HERE / "logs" / "ra" / "repeat_n4_r16_partial_count.txt"
    if p4.exists():
        rec["four_symbols_rank16_repeat_partial"] = {"seeds_done": int(p4.read_text().split()[0]), "of": 350, "note": "stopped; not needed for the six-symbol classification"}
    out.write_text(json.dumps(rec, indent=0))
    print(json.dumps({k: (v if k != "three_symbols_rank8" else {a: b for a, b in v.items() if a not in ("sample_classes", "structured_per_case_found", "structured_per_case_stats")}) for k, v in rec.items()})[:3000])
    print("wrote", out)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
