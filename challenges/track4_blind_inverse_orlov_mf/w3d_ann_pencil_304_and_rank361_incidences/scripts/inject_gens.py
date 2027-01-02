#!/usr/bin/env python3
"""inject_gens.py: re-derive the recovered atom generators from a cached ann12 dump.

The pencil step is cheap once the Hessian dump exists, so this records the recovered generators
into an existing solution file without re-running the Kapustin-Li blocks or the kernel.
"""
import json, random, sys
from itertools import combinations
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from hlib import from_json_poly, pclean, to_json_poly
from katom import atom_from_generators
from pencil import pencil_blocks, block_projectors, atom_generators
from w3d import _pencil_line_scan
ROOT = Path(__file__).resolve().parent.parent
SCRATCH = ROOT / ".build_cache" / "scratch"

def main(tag):
    inst = json.loads((ROOT / "data" / f"{tag}.json").read_text()); p = inst["blind"]["p"]
    F = from_json_poly(inst["blind"]["F1"])
    dump = SCRATCH / f"{tag}.r.ann12"
    if not dump.exists():
        dump = SCRATCH / f"{tag}.ann12"
    rep = pencil_blocks(str(dump), p, random.Random(20270102))
    if rep["status"] != "ok":
        print(tag, "pencil failed", rep["status"]); return
    proj = block_projectors(rep, p)
    gens_all = []
    for a in range(len(rep["block_dims"])):
        info = atom_generators(proj, a, p, dmax=4, cap=6)
        gl = [g for g in info["gens"] if pclean(g, p)]
        if len(gl) < 3:
            continue
        at = None
        for trip in combinations(range(len(gl)), 3):
            at = atom_from_generators(F, [gl[i] for i in trip], p)
            if at is not None:
                gens_all.append([gl[i] for i in trip]); break
        if at is None:
            at, ch, n = _pencil_line_scan(F, info, p)
            if at is not None:
                gens_all.append(at["gens"])
    path = ROOT / "data" / f"{tag}_w3d_pencil.json"
    rec = json.loads(path.read_text()) if path.exists() else {}
    rec["recovered_generators"] = [[to_json_poly(g) for g in gl] for gl in gens_all]
    path.write_text(json.dumps(rec, default=str, indent=1))
    print(f"[{tag}] injected {len(gens_all)} recovered generator triples")

for t in sys.argv[1:]: main(t)
