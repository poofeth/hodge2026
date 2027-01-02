#!/usr/bin/env python3
"""probe_planes.py: blind fingerprint of the sixteen plane instance and what a solver can see."""
import json, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from blind2 import graded_annihilator, fingerprint
from hlib import (from_json_poly, ideal_degree_part, intersect_rowspaces, monomials, poly_of,
                  rank_mod, row_space, vec_of)
from w3lib import in_span
ROOT = Path(__file__).resolve().parent.parent
SCRATCH = ROOT/".build_cache"/"scratch"; SCRATCH.mkdir(parents=True, exist_ok=True)

def main(tag):
    inst = json.loads((ROOT/"data"/f"{tag}.json").read_text()); p = inst["blind"]["p"]
    t0 = time.time()
    ann = graded_annihilator(inst["blind"]["F1"], inst["blind"]["P_target"], p, str(SCRATCH/f"{tag}.hdump"))
    fp = fingerprint(ann, p)
    print(f"[{tag}] dims {fp['annihilator_dims']} hessian_rank {fp['hessian_rank']} "
          f"anchor degree {fp['anchor_degree']} dim {fp['anchor_dim']} ({time.time()-t0:.1f}s)", flush=True)
    A = ann["a"]
    atoms = [[from_json_poly(g) for g in at["gens"]] for at in inst["hidden"]["atoms"]]
    # diagnosis: the common degree 6 system as a subspace of the degree 6 annihilator
    C = None
    for u in atoms:
        R = row_space(ideal_degree_part(u, 6, p), p)
        C = R if C is None else intersect_rowspaces(C, R, p)
    print(f"  common degree 6 system dim {C.shape[0]}, inside a_6 of dim {A[6].shape[0]}: "
          f"{all(in_span(A[6], r, p) for r in C)}", flush=True)
    out = {"tag": tag, "fingerprint": fp, "common_degree6_dim": int(C.shape[0]),
           "common_system_inside_a6": bool(all(in_span(A[6], r, p) for r in C)),
           "atoms": len(atoms), "measured_hessian_rank": inst["meta"]["hessian_rank"]}
    (ROOT/"data"/f"{tag}_w3c_probe.json").write_text(json.dumps(out, default=str, indent=1))

for t in sys.argv[1:]: main(t)
