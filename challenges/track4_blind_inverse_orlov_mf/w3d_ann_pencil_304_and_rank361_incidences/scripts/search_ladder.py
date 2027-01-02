#!/usr/bin/env python3
"""search_ladder.py: search for configurations whose rank ladder value exceeds 300.

Uses the linkage pair bound of `ladder`, which matched the measured Hessian rank on all 14
Wave 3b fixtures, so a configuration can be scored without any Hessian at all.
"""
import json, random, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from hlib import pclean, pdeg, poly_of, rand_form, to_json_poly, run_hlab
from katom import common_degree6, is_regular_sequence
import ladder

P = 251
ROOT = Path(__file__).resolve().parent.parent

def smooth(F, p=P):
    return bool(run_hlab("tower", p, {"F_monomials": to_json_poly(F)}).get("smooth"))

def attempt(specs, seed, tries=6):
    rng = random.Random(seed)
    atoms = []
    for s in specs:
        for _ in range(40):
            u = [rand_form(d, P, rng) for d in s]
            if is_regular_sequence(u, P, dmax=7):
                atoms.append(u); break
        else:
            return {"status": "no_regular_sequence"}
    C6 = common_degree6(atoms, P)
    out = {"profiles": specs, "k": len(specs), "common_degree6_dim": int(C6.shape[0]),
           "codim_sum": None}
    if C6.shape[0] < 1:
        out["status"] = "empty_common_system"; return out
    for _ in range(tries):
        c = np.array([rng.randrange(P) for _ in range(C6.shape[0])], dtype=np.int64)
        F = poly_of((c @ C6) % P, 6, P)
        if not pclean(F, P) or pdeg(F) != 6: continue
        if not smooth(F): continue
        b = ladder.pair_bound(F, atoms, P)
        out.update(b); out["status"] = b.get("status", "ok"); out["F_smooth"] = True
        return out
    out["status"] = "no_smooth_member"
    return out

def main():
    plan = json.loads(sys.argv[1]) if len(sys.argv) > 1 else None
    if plan is None:
        plan = [{"specs": [[1,1,1]], "seed": 41001},
                {"specs": [[1,1,2]], "seed": 41002},
                {"specs": [[1,1,1]]*4, "seed": 41004},
                {"specs": [[1,1,1]]*8, "seed": 41008},
                {"specs": [[1,1,1]]*12, "seed": 41012},
                {"specs": [[1,1,1]]*14, "seed": 41014},
                {"specs": [[1,1,1]]*15, "seed": 41015},
                {"specs": [[1,1,1]]*16, "seed": 41016},
                {"specs": [[1,1,1]]*17, "seed": 41017}]
    res = []
    for job in plan:
        t0 = time.time()
        r = attempt(job["specs"], job["seed"])
        r["seconds"] = round(time.time()-t0, 1)
        res.append(r)
        prof = r["profiles"][0] if len(set(map(tuple,r["profiles"])))==1 else r["profiles"]
        print(f"k={r['k']:2d} {prof} C6={r.get('common_degree6_dim')} status={r['status']} "
              f"bound={r.get('rank_bound')} sum_singles={r.get('sum_of_single_bounds')} "
              f"singles={[q['single_bound'] for q in r.get('per_atom',[])][:4]} ({r['seconds']}s)",
              flush=True)
    (ROOT/"data"/"ladder_search.json").write_text(json.dumps(res, indent=1, default=str))

main()
