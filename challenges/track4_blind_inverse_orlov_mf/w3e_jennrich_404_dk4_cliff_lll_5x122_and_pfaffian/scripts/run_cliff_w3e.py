#!/usr/bin/env python3
"""run_cliff_w3e.py: the d_K <= 4 side of the phase transition, probed on a real fixture.

For any subspace K_j of R_6 of dimension j, dim(K_j R_6) <= 426 j - C(j, 2), so
dim N'(K_j) >= 1751 - 426 j + C(j, 2), which is 53 at j = 4 and negative at j = 5.  A target with
rank(H_P) = 426 - j has K = Ann(P)_6 of dimension j, so the same count is the phase transition
law for targets.  No constructed algebraic target reaches rank 422 (REPORT section 4), so the
law is probed here by building N' from only j generic elements of Ann(P)_6 of a fixture whose own
d_K is larger, with the true target P kept for the pencil and for the acceptance kernel.

For each j the run records dim N'(K_j), the rank progression, whether the plain pencil splits, and
whether the degree 1 annihilator filter recovers span(P_a) and then every atom.
Usage: python3 -B scripts/run_cliff_w3e.py <tag> j [j ...]
"""
import json
import random
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from annfilter import deg1_kernel            # noqa: E402
from hlib import read_hdump, to_json_poly    # noqa: E402
from w3d import score_against_hidden         # noqa: E402
from w3e import ann12x, pencil_blocks_refined, solve_deg1_blind   # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
SCRATCH = ROOT / ".build_cache" / "scratch"
SCRATCH.mkdir(parents=True, exist_ok=True)


def probe(tag: str, j: int) -> dict:
    inst = json.loads((ROOT / "data" / f"{tag}.json").read_text())
    b = inst["blind"]
    p, k = b["p"], int(inst["meta"]["planes"])
    dump = str(SCRATCH / f"{tag}.cliff.g{j}.ann12")
    t0 = time.time()
    meta = ann12x(b["F1"], b["P_target"], p, dump, max_gens=j, stale_limit=1,
                  dump_limit=600)
    D = int(meta["nprime_dim"])
    bound = max(0, 1751 - (426 * j - j * (j - 1) // 2))
    rec = {"fixture": tag, "j": j, "planted_atoms": k, "hessian_rank": meta.get("hessian_rank"),
           "image_bound_Ann_R13_of_KjR5": 1686 - 246 * j,
           "rank_progress": meta.get("rank_progress"), "nprime_dim": D,
           "count_lower_bound": bound, "nprime_exceeds_k": D > k,
           "dumped": meta.get("dumped")}
    print(f"[{tag}] j = {j}: dim N'(K_j) = {D} (count bound {bound}, atoms {k}), "
          f"progress {meta.get('rank_progress')}", flush=True)
    # 1. the plain pencil with Q drawn from N'(K_j)
    if meta.get("dumped") == D:
        rep = pencil_blocks_refined(dump, p, random.Random(5), n_pencils=1, max_tries=4)
        notes = [t.get("note") for t in rep.get("tries", []) if t.get("note")]
        rec["pencil_status"] = rep["status"]
        rec["pencil_block_dims"] = rep.get("block_dims")
        rec["pencil_notes"] = notes
        print(f"    plain pencil: {rep['status']} {rep.get('block_dims') or notes}", flush=True)
    # 2. the degree 1 annihilator filter
    if meta.get("dumped") == D and 4 * D <= 1686:
        out = solve_deg1_blind(b["F1"], b["P_target"], p, dump, max_gens=j, stale_limit=1,
                               cid=f"cliff_{tag}_{j}", dump_limit=600, verbose=False)
        sc = score_against_hidden(out, inst, p) if "_gens" in out else {}
        out.pop("_gens", None)
        rec["filter"] = {"status": out["status"], "kernel": out.get("kernel"),
                         "filter": out.get("filter"), "atom_count": out.get("atom_count"),
                         "matched": sc.get("matched"), "bijection": sc.get("bijection")}
        print(f"    degree 1 filter: {out['status']} {out.get('kernel')} matched "
              f"{sc.get('matched')}", flush=True)
    elif meta.get("dumped") == D:
        # the filter system has more unknowns than R_13 has dimensions, measure its kernel anyway
        _, C6, Hs = read_hdump(dump)
        rng = random.Random(3)
        W = np.array([[rng.randrange(p) for _ in range(6)] for _ in range(4)], dtype=np.int64)
        K, info = deg1_kernel(C6, Hs[1:], p, W)
        # every product w Q with Q in N'(K_j) is killed by K_j, so it lies in the annihilator of
        # K_j R_5 inside R_13, of dimension 1686 - 246 j, which bounds the rank of the system
        ann = 1686 - 246 * j
        rec["filter"] = {"status": "kernel_swamped" if K.shape[0] > k else "ok",
                         "filter": info, "planted_terms": k,
                         "count_lower_bound_on_kernel": 4 * D - 1686,
                         "refined_kernel_lower_bound": 4 * D - ann}
        print(f"    degree 1 filter: kernel {K.shape[0]} (lower bound {4 * D - ann} from the "
              f"annihilator of K_j R_5, planted {k})", flush=True)
    rec["seconds"] = round(time.time() - t0, 1)
    return rec


if __name__ == "__main__":
    tag = sys.argv[1]
    js = [int(x) for x in sys.argv[2:]] or [5, 4, 3]
    path = ROOT / "data" / f"{tag}_w3e_cliff.json"
    old = json.loads(path.read_text()) if path.exists() else {}
    for j in js:
        old[str(j)] = probe(tag, j)
        path.write_text(json.dumps(old, default=str, indent=1))
