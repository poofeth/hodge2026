#!/usr/bin/env python3
import json, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from hlib import from_json_poly
import w3c, score
ROOT = Path(__file__).resolve().parent.parent
SCRATCH = ROOT/".build_cache"/"scratch"; SCRATCH.mkdir(parents=True, exist_ok=True)
for tag in sys.argv[1:]:
    inst = json.loads((ROOT/"data"/f"{tag}.json").read_text()); p = inst["blind"]["p"]
    rep = w3c.solve_mix_deg5(inst["blind"]["F1"], inst["blind"]["P_target"], p, str(SCRATCH/f"{tag}.hdump"))
    print(f"[{tag}] status {rep.get('status')}", flush=True)
    if rep.get("status") == "ok":
        acc = score.accept(inst["blind"]["F1"], inst["blind"]["P_target"], rep["atoms"], p, tag)
        print(f"  kernel: {acc.get('status')} {acc.get('kernel')} weights {acc.get('weights')}", flush=True)
        planted = [[from_json_poly(g) for g in at["gens"]] for at in inst["hidden"]["atoms"]]
        recov = [[from_json_poly(g) for g in at["gens"]] for at in rep["atoms"]]
        perm, detail = score.ideal_match(recov, planted, p, deg=3)
        print(f"  ideal match permutation {perm}", flush=True)
        rep["acceptance"] = acc; rep["ideal_match"] = perm
    (ROOT/"data"/f"{tag}_w3c_report.json").write_text(json.dumps(rep, default=str, indent=1))
