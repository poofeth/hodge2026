#!/usr/bin/env python3
"""run_pencil.py: run the Wave 3d pencil cascade on fixtures and record the results."""
import json, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from w3d import solve_pencil, score_against_hidden
ROOT = Path(__file__).resolve().parent.parent
SCRATCH = ROOT / ".build_cache" / "scratch"; SCRATCH.mkdir(parents=True, exist_ok=True)

def main(tag):
    inst = json.loads((ROOT / "data" / f"{tag}.json").read_text())
    p = inst["blind"]["p"]
    print(f"== {tag} (planted atoms {inst['meta'].get('atoms')}, measured rank "
          f"{inst['meta'].get('hessian_rank')}) ==", flush=True)
    out = solve_pencil(inst["blind"]["F1"], inst["blind"]["P_target"], p,
                       str(SCRATCH / f"{tag}.r.ann12"), cid=f"w3d_{tag}")
    sc = score_against_hidden(out, inst, p)
    from hlib import to_json_poly
    out["recovered_generators"] = [[to_json_poly(g) for g in gl] for gl in out.get("_gens", [])]
    out.pop("_blocks", None); out.pop("_gens", None)
    out["score"] = sc
    print(f"  status {out['status']} kernel {out.get('kernel')}", flush=True)
    print(f"  score {sc}", flush=True)
    (ROOT / "data" / f"{tag}_w3d_pencil.json").write_text(json.dumps(out, default=str, indent=1))
    return out

for t in sys.argv[1:]: main(t)
