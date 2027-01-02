#!/usr/bin/env python3
"""probe_mix.py: degree 5 anchor structure of the a_4 = 0 mixed configurations."""
import json, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from blind2 import graded_annihilator, fingerprint
from hlib import (from_json_poly, monomials, pmul, poly_of, rank_mod, row_space, vec_of, pdeg)
from multi import graded_syzygies, syzygy_matrix_e
from w3lib import in_span
import deg5
ROOT = Path(__file__).resolve().parent.parent
SCRATCH = ROOT/".build_cache"/"scratch"; SCRATCH.mkdir(parents=True, exist_ok=True)

def main(tag):
    inst = json.loads((ROOT/"data"/f"{tag}.json").read_text()); p = inst["blind"]["p"]
    t0=time.time()
    ann = graded_annihilator(inst["blind"]["F1"], inst["blind"]["P_target"], p, str(SCRATCH/f"{tag}.hdump"))
    fp = fingerprint(ann, p); A = ann["a"]; d0 = fp["anchor_degree"]; anchor = A[d0]
    print(f"[{tag}] dims {fp['annihilator_dims']} rank {fp['hessian_rank']} anchor deg {d0} dim {anchor.shape[0]} ({time.time()-t0:.1f}s)", flush=True)
    # diagnosis: the planted structured products
    atoms = [[from_json_poly(g) for g in at["gens"]] for at in inst["hidden"]["atoms"]]
    profs = [sorted(pdeg(g) for g in at) for at in atoms]
    print(f"  planted profiles {profs}", flush=True)
    lins = [g for at in atoms for g in at if pdeg(g)==1]
    Pl = {(0,)*6: 1}
    for l in lins: Pl = pmul(Pl, l, p)
    print(f"  {len(lins)} linear generators, their product has degree {pdeg(Pl)}", flush=True)
    for ai, at in enumerate(atoms):
        quads = [g for g in at if pdeg(g)==2]
        if len(quads)==3 and pdeg(Pl)+2 == d0:
            hits = [in_span(anchor, vec_of(pmul(q, Pl, p), d0, p), p) for q in quads]
            print(f"   atom {ai} quadrics times the linear product in a_{d0}: {hits}", flush=True)
    # blind: the cone tensor
    K, n, rk = deg5.cone_tensor(anchor, d0, p)
    print(f"  cone tensor image rank {rk}, kernel dim {K.shape[0]}", flush=True)
    # blind: syzygies with linear and with quadratic coefficients
    for e in (1, 2):
        t1=time.time()
        Syz, lab, nn = graded_syzygies(row_space(anchor, p), d0, e, p)
        prof = {}
        mats = [syzygy_matrix_e(r, lab, nn, e, p) for r in Syz]
        for Mx in mats:
            r = rank_mod(Mx, p); prof[r] = prof.get(r,0)+1
        print(f"  degree {e} syzygy module dim {Syz.shape[0]} (source {nn*len(monomials(e))}, "
              f"target dim S_{d0+e}={len(monomials(d0+e))}) rank profile {dict(sorted(prof.items()))} "
              f"({time.time()-t1:.1f}s)", flush=True)
        if e == 2 and 0 < Syz.shape[0] <= 12:
            from katom import syzygy_coefficient_span
            for i, Mx in enumerate(mats):
                sp = row_space(Mx, p)
                print(f"    syzygy {i}: rank {rank_mod(Mx,p)}, coefficient span dim {sp.shape[0]}", flush=True)

for t in sys.argv[1:]: main(t)
