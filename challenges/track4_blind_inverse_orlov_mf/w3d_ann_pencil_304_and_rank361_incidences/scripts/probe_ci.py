#!/usr/bin/env python3
"""probe_ci.py: structure of the ciplusres_222_223 degree 4 anchor, and the MinRank question.

Three things are measured here, all blind except where a line is explicitly marked as diagnosis:

 1. the graded annihilator and the cubic anchor a_3;
 2. the colon profile tau(q) = dim { s in S_2 : q s in a_4 }, which is the exact blind test whose
    solution locus is the union of the two hidden net pieces;
 3. the projected quadratic syzygy module and its rank strata.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from blind2 import fingerprint, graded_annihilator, quadratic_syzygies, syzygy_matrix
from hlib import (NV, from_json_poly, ideal_degree_part, left_kernel, mon_index, monomials,
                  nullspace_right, pmul, poly_of, rank_mod, row_space, vec_of)
from w3lib import complement, in_span, span_rows

ROOT = Path(__file__).resolve().parent.parent
SCRATCH = ROOT / ".build_cache" / "scratch"
SCRATCH.mkdir(parents=True, exist_ok=True)


def colon_dim(q: dict, anchor: np.ndarray, p: int) -> int:
    """dim { s in S_2 : q s lies in rowspace(anchor) }, for anchor in degree 4."""
    R = row_space(anchor, p)
    L = nullspace_right(R, p)
    rows = []
    for m in monomials(2):
        rows.append((L @ vec_of(pmul(q, {m: 1}, p), 4, p)) % p)
    return int(left_kernel(np.array(rows, dtype=np.int64), p).shape[0])


def main(tag="ciplusres_222_223"):
    inst = json.loads((ROOT / "data" / f"{tag}.json").read_text())
    p = inst["blind"]["p"]
    out = {"tag": tag, "p": p}
    t0 = time.time()
    ann = graded_annihilator(inst["blind"]["F1"], inst["blind"]["P_target"], p,
                             str(SCRATCH / f"{tag}.hdump"))
    fp = fingerprint(ann, p)
    out["fingerprint"] = fp
    print(f"[{tag}] dims {fp['annihilator_dims']} hessian_rank {fp['hessian_rank']} "
          f"({time.time()-t0:.1f}s)", flush=True)
    A = ann["a"]
    a3, a4 = A[3], A[4]
    print(f"  a_3 dim {a3.shape[0]}, a_4 dim {a4.shape[0]}, a_5 dim {A[5].shape[0]}", flush=True)

    # --- diagnosis only: what the planted generators are -----------------------------------
    hid = inst["hidden"]
    print(f"  hidden keys: {sorted(hid)}", flush=True)
    planted = {}
    for key in ("atoms", "u", "up", "w", "v", "D"):
        if key in hid:
            planted[key] = hid[key]
    if "atoms" in hid:
        for i, at in enumerate(hid["atoms"]):
            gens = [from_json_poly(g) for g in at["gens"]]
            degs = sorted(max(sum(m) for m in g) for g in gens)
            print(f"   planted atom {i}: generator degrees {degs}", flush=True)
            for g, dg in zip(gens, [max(sum(m) for m in g) for g in gens]):
                if dg == 3:
                    print(f"     cubic generator in a_3? "
                          f"{in_span(a3, vec_of(g, 3, p), p)}", flush=True)

    # --- blind colon profile ----------------------------------------------------------------
    rng = np.random.default_rng(20270116)
    rand_tau = []
    for _ in range(6):
        q = poly_of(rng.integers(0, p, size=len(monomials(2))), 2, p)
        rand_tau.append(colon_dim(q, a4, p))
    out["tau_random"] = rand_tau
    print(f"  tau on 6 random quadrics: {rand_tau}", flush=True)
    if "atoms" in hid:
        for i, at in enumerate(hid["atoms"]):
            gens = [from_json_poly(g) for g in at["gens"]]
            taus = [colon_dim(g, a4, p) for g in gens if max(sum(m) for m in g) == 2]
            print(f"   tau on planted atom {i} quadrics: {taus}", flush=True)
            out[f"tau_atom{i}"] = taus

    # --- projected syzygy module ------------------------------------------------------------
    stale = ideal_degree_part([poly_of(r, 3, p) for r in a3], 4, p) if a3.shape[0] else None
    if stale is not None and stale.size:
        St = row_space(stale, p)
        print(f"  stale part (a_3 times S_1) dim {St.shape[0]}", flush=True)
        C = complement(row_space(a4, p), St, p)
        print(f"  projected anchor dim {C.shape[0]}", flush=True)
        out["stale_dim"] = int(St.shape[0])
        out["projected_anchor_dim"] = int(C.shape[0])
    Syz, lab, n = quadratic_syzygies(row_space(a4, p), 4, p)
    print(f"  full quadratic syzygy module dim {Syz.shape[0]} inside {n} x 21", flush=True)
    out["syzygy_dim_full"] = int(Syz.shape[0])
    (ROOT / "data" / f"{tag}_w3c_probe.json").write_text(json.dumps(out, default=str, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:])
