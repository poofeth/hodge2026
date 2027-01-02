#!/usr/bin/env python3
"""ci_rank_check.py: measured Hessian ranks of single Koszul atoms with d_i + d_j >= 6.

For each profile (d_1, d_2, d_3): random u of those degrees and random partners g of degrees
6 - d_i, F = sum u_i g_i, smoothness certified, the Koszul class by hlab klmany, and rank(H_P).
The closed form of Wave 3c gives 138, 90, 17 for (3,3,3), (2,2,4), (1,1,5); the Hilbert series of
the six generator complete intersection (u, g) gives 141, 92, 19.
"""
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from hlib import padd, pmul, rand_form, run_hlab, to_json_poly   # noqa: E402
from katom import atom_from_generators                             # noqa: E402
from w3e import klmany                                             # noqa: E402

P = 251
ROOT = Path(__file__).resolve().parent.parent
out = {}
for degs in ([3, 3, 3], [2, 2, 4], [1, 1, 5]):
    rng = random.Random(600000 + 100 * degs[0] + 10 * degs[1] + degs[2])
    rec = None
    for attempt in range(6):
        u = [rand_form(d, P, rng) for d in degs]
        g = [rand_form(6 - d, P, rng) for d in degs]
        F = {}
        for a, b in zip(u, g):
            F = padd(F, pmul(a, b, P), P)
        if not run_hlab("tower", P, {"F_monomials": to_json_poly(F)}).get("smooth"):
            continue
        at = atom_from_generators(F, u, P)
        if at is None:
            continue
        km = klmany(F, [(at["A"], at["B"])], P)
        rk = run_hlab("hker", P, {"F_monomials": to_json_poly(F),
                                  "P_list": [km["classes"][0]]})["results"][0]["rank"]
        rec = {"profile": degs, "attempt": attempt, "hessian_rank": rk,
               "entry_degrees": at["entry_degrees"]}
        break
    out["".join(map(str, degs))] = rec
    print(rec, flush=True)
(ROOT / "data" / "w3e_ci_rank_check.json").write_text(json.dumps(out, indent=1))
