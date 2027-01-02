#!/usr/bin/env python3
"""gen_pfaffg.py: graded 5 x 5 skew Pfaffian surface atoms, one per weight pattern.

For weights e = (e_1, ..., e_5) the entry M_ij has degree e_i + e_j and the Pfaffian generators
have degrees g_i = E - e_i, E = sum e.  Every pattern with entries in degrees 1..5 and generators in
degrees 2..5 gives a rank 6 factorization N N^# = F I_6 with all entries in degrees 1..5, where
N = [[M, v], [-v^T, 0]] and F = sum_i v_i (+-) Pf_i.  For each pattern: build M, check the Hilbert
function of S / Pf_4(M) against the resolution, draw F in (I_Z)_6, certify smoothness, build the
factorization, and measure rank(H_{P_Z}) and the containment I_{Z,6} in Ann(P_Z)_6.
Usage: python3 -B scripts/gen_pfaffg.py <e2 as comma list, twice the weights> [...]
"""
import json
import random
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from hlib import check_mf, ideal_degree_part, monomials, pclean, pdeg, poly_of, rank_mod, row_space, to_json_poly  # noqa
from katom import common_degree6          # noqa: E402
from pfaff import border, mf_entry_degrees, pf_vector5, pfaffian_hilbert, pfaffian_mf, random_skew_graded  # noqa
from gen_pfaff import containment, hessian_data, smooth   # noqa: E402
from w3e import klmany                    # noqa: E402

P = 251
ROOT = HERE.parent


def build(e2, seed, log=print):
    t0 = time.time()
    rng = random.Random(seed)
    tag = "pfg_" + "".join(str(x) for x in e2)
    for attempt in range(8):
        M = random_skew_graded(e2, rng, P)
        q = pf_vector5(M, P)
        hz = [len(monomials(d)) - (rank_mod(ideal_degree_part(q, d, P), P) if d >= 2 else 0)
              for d in range(8)]
        want = [pfaffian_hilbert(e2, d) for d in range(8)]
        if hz != want:
            log(f"  [{tag}] attempt {attempt}: Hilbert function {hz} != {want}")
            continue
        C6 = row_space(ideal_degree_part(q, 6, P), P)
        F = None
        for trial in range(6):
            c = np.array([rng.randrange(P) for _ in range(C6.shape[0])], dtype=np.int64)
            cand = poly_of((c @ C6) % P, 6, P)
            if pclean(cand, P) and pdeg(cand) == 6 and smooth(cand):
                F = cand
                break
        if F is None:
            log(f"  [{tag}] attempt {attempt}: no smooth member of (I_Z)_6")
            continue
        N = border(M, F, P)
        if N is None:
            continue
        A, B = pfaffian_mf(N, P)
        if not check_mf(A, B, F, P):
            log(f"  [{tag}] attempt {attempt}: factorization identity failed")
            continue
        km = klmany(F, [(A, B)], P)
        F_json = to_json_poly(F)
        PZ = km["classes"][0]
        rk = hessian_data(F_json, [PZ])[0]
        scratch = ROOT / ".build_cache" / "scratch"
        scratch.mkdir(parents=True, exist_ok=True)
        cont = containment(F_json, PZ, q, str(scratch / f"{tag}_PZ.hdump"))
        rec = {"tag": tag, "e2": list(e2), "generator_degrees": sorted(pdeg(f) for f in q),
               "H_Z": hz, "codim_IZ6": hz[6], "dim_IZ6": 462 - hz[6],
               "hessian_rank": rk, "ratio": round(rk / hz[6], 4),
               "H_minus_35": hz[6] - 35, "entry_degrees": mf_entry_degrees(A, B),
               "containment": cont, "seconds": round(time.time() - t0, 1)}
        log(f"  [{tag}] codim {hz[6]}, rank {rk}, ratio {rec['ratio']}, H - 35 = {hz[6] - 35}, "
            f"entries {rec['entry_degrees']}, containment {cont['I_Z6_inside_Ann6']}, "
            f"{rec['seconds']} s")
        return rec, {"meta": rec, "blind": {"p": P, "F1": F_json, "P_target": PZ},
                     "hidden": {"M": [[to_json_poly(f) for f in row] for row in M],
                                "atoms": [{"gens": [to_json_poly(f) for f in q],
                                           "kind": "pfaffian", "P": PZ}]}}
    return {"tag": tag, "e2": list(e2), "status": "failed"}, None


if __name__ == "__main__":
    out_path = ROOT / "data" / "w3e_pfaffian_graded.json"
    allrec = json.loads(out_path.read_text()) if out_path.exists() else {}
    for arg in sys.argv[1:]:
        e2 = [int(x) for x in arg.split(",")]
        rec, inst = build(e2, 560000 + sum(i * x for i, x in enumerate(e2)),
                          log=lambda s: print(s, flush=True))
        allrec[rec["tag"]] = rec
        if inst is not None:
            (ROOT / "data" / f"{rec['tag']}.json").write_text(json.dumps(inst))
        # merge with whatever other processes wrote meanwhile
        cur = json.loads(out_path.read_text()) if out_path.exists() else {}
        cur.update({rec["tag"]: rec})
        out_path.write_text(json.dumps(cur, indent=1))
