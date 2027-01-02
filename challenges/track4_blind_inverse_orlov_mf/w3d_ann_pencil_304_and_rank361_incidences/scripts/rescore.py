#!/usr/bin/env python3
"""rescore.py: score the recorded recovered generators against the planted atom ideals."""
import json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from hlib import from_json_poly, ideal_degree_part, pdeg, rank_mod, row_space
ROOT = Path(__file__).resolve().parent.parent

def main(tag):
    inst = json.loads((ROOT / "data" / f"{tag}.json").read_text()); p = inst["blind"]["p"]
    path = ROOT / "data" / f"{tag}_w3d_pencil.json"
    rec = json.loads(path.read_text())
    gsets = [[from_json_poly(g) for g in gl] for gl in rec.get("recovered_generators", [])]
    h = inst.get("hidden", {})
    planted = [[from_json_poly(g) for g in at["gens"]] for at in h.get("atoms", [])]
    if not planted:
        for key in ("u", "up"):
            if key in h:
                planted.append([from_json_poly(g) for g in h[key]])
    pl6 = [row_space(ideal_degree_part(g, 6, p), p) for g in planted]
    perm, matched = [], 0
    for gl in gsets:
        R = row_space(ideal_degree_part(gl, 6, p), p)
        hit = next((j for j, B in enumerate(pl6) if j not in perm and R.shape == B.shape
                    and rank_mod(np.vstack([R, B]), p) == R.shape[0]), -1)
        perm.append(hit)
        matched += 1 if hit >= 0 else 0
    sc = {"scored": True, "planted_atoms": len(planted), "recovered": len(gsets),
          "matched": matched, "permutation": perm,
          "planted_gen_degrees": [sorted(pdeg(g) for g in gl) for gl in planted],
          "recovered_gen_degrees": [sorted(pdeg(g) for g in gl) for gl in gsets],
          "bijection": bool(matched == len(planted) == len(gsets) and len(set(perm)) == len(perm))}
    rec["score"] = sc
    path.write_text(json.dumps(rec, default=str, indent=1))
    print(f"[{tag}] {sc['matched']}/{sc['planted_atoms']} ideals matched, bijection "
          f"{sc['bijection']}, permutation {sc['permutation']}")

for t in sys.argv[1:]: main(t)
