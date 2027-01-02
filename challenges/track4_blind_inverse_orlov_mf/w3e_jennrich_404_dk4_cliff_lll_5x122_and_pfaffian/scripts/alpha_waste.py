#!/usr/bin/env python3
"""alpha_waste.py: Hessian ranks of sub-targets on the alpha plane fixtures.

On one sextic, the target supported on the first s alpha planes has rank 19 s - (C(s,2) - r_e(s))
where r_e(s) is the rank of the node conditions on the direct sum of the nine dimensional spaces
J_a = Jac(F)_6 restricted to each plane.  Measured here for s = 6..13 and for the ruling planes.
Usage: python3 -B scripts/alpha_waste.py inc22_alpha [inc22b_alpha]
"""
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from hlib import run_hlab, to_json_poly   # noqa: E402

ROOT = Path(__file__).resolve().parent.parent


def comb(ats, idx, rng, p):
    acc = {}
    for i in idx:
        w = rng.randrange(1, p)
        for t in ats[i]["P"]:
            key = tuple(t[:6])
            acc[key] = (acc.get(key, 0) + w * t[6]) % p
    return to_json_poly({m: c for m, c in acc.items() if c})


out = {}
path = ROOT / "data" / "w3e_alpha_waste.json"
for tag in sys.argv[1:]:
    inst = json.loads((ROOT / "data" / f"{tag}.json").read_text())
    p = inst["blind"]["p"]
    ats = inst["hidden"]["atoms"]
    k = len(ats)
    s = int(inst["meta"]["construction"]["s"])
    rng = random.Random(5)
    subs = {f"alpha_{t}": list(range(t)) for t in range(6, s + 1)}
    subs["ruling_all"] = list(range(s, k))
    subs["all"] = list(range(k))
    names = list(subs)
    res = run_hlab("hker", p, {"F_monomials": inst["blind"]["F1"],
                               "P_list": [comb(ats, subs[n], rng, p) for n in names]},
                   timeout=7200)
    rows = []
    for n, r in zip(names, res["results"]):
        t = len(subs[n])
        rec = {"subset": n, "planes": t, "rank": r["rank"], "19_times_planes": 19 * t}
        if n.startswith("alpha_"):
            m = t * (t - 1) // 2
            rec["nodes"] = m
            rec["node_rank_measured"] = int(m - (19 * t - r["rank"]))
            rec["law_6s_minus_20"] = 6 * t - 20
        rows.append(rec)
        print(tag, rec, flush=True)
    out[tag] = rows
path.write_text(json.dumps(out, indent=1))
