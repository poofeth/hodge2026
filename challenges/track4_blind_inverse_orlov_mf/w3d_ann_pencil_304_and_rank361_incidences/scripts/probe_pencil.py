#!/usr/bin/env python3
"""probe_pencil.py: run the annihilator-ideal pencil on a fixture and report the blocks."""
import json, random, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from pencil import ann12, pencil_blocks, block_projectors, atom_generators
from hlib import from_json_poly, pdeg, rank_mod, row_space, vec_of
ROOT = Path(__file__).resolve().parent.parent
SCRATCH = ROOT / ".build_cache" / "scratch"; SCRATCH.mkdir(parents=True, exist_ok=True)

def main(tag):
    inst = json.loads((ROOT / "data" / f"{tag}.json").read_text())
    p = inst["blind"]["p"]
    t0 = time.time()
    meta = ann12(inst["blind"]["F1"], inst["blind"]["P_target"], p, str(SCRATCH / f"{tag}.ann12"))
    if meta.get("status") != "OK":
        print(tag, "ann12 FAIL", str(meta)[:200]); return
    print(f"[{tag}] hessian_rank {meta['hessian_rank']} dim N' {meta['nprime_dim']} ({time.time()-t0:.1f}s)", flush=True)
    rng = random.Random(20270102)
    rep = pencil_blocks(str(SCRATCH / f"{tag}.ann12"), p, rng)
    print(f"  pencil: {rep['status']} dim A_6 {rep.get('dim_A6')} blocks {rep.get('block_dims')} "
          f"tries {len(rep.get('tries',[]))}", flush=True)
    if rep["status"] != "ok":
        print("  tries detail:", rep.get("tries")); return
    proj = block_projectors(rep, p)
    hid = inst.get("hidden", {}).get("atoms", [])
    planted = [row_space(np.array([vec_of(from_json_poly(g), pdeg(from_json_poly(g)), p)
                                  for g in at["gens"]], dtype=object), 1, p) if False else
               [from_json_poly(g) for g in at["gens"]] for at in hid]
    for a in range(len(rep["block_dims"])):
        info = atom_generators(proj, a, p)
        print(f"  atom {a}: block {rep['block_dims'][a]} ann_dims {info['ann_dims']} "
              f"gen degrees {info['degrees']}", flush=True)
    print(f"  total {time.time()-t0:.1f}s", flush=True)

for t in sys.argv[1:]: main(t)
