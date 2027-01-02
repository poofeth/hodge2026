#!/usr/bin/env python3
"""run_deg1_w3e.py: blind plane recovery by the degree 1 annihilator tensor inside N'.

Usage: python3 -B scripts/run_deg1_w3e.py <tag> [max_gens]
max_gens = j builds N'(K_j) from j generic elements of Ann(P)_6 only (the d_K = j probe).
"""
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from hlib import to_json_poly              # noqa: E402
from w3d import score_against_hidden       # noqa: E402
from w3e import solve_deg1_blind           # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
SCRATCH = ROOT / ".build_cache" / "scratch"
SCRATCH.mkdir(parents=True, exist_ok=True)

tag = sys.argv[1]
mg = int(sys.argv[2]) if len(sys.argv) > 2 else 40
inst = json.loads((ROOT / "data" / f"{tag}.json").read_text())
blind = inst["blind"]
t0 = time.time()
print(f"== {tag}: degree 1 annihilator tensor, generators of Ann(P)_6 used <= {mg} ==", flush=True)
out = solve_deg1_blind(blind["F1"], blind["P_target"], blind["p"],
                       str(SCRATCH / f"{tag}.deg1.g{mg}.ann12"), max_gens=mg, cid=f"w3e_deg1_{tag}")
sc = score_against_hidden(out, inst, blind["p"]) if "_gens" in out else {}
out["recovered_generators"] = [[to_json_poly(g) for g in gl] for gl in out.pop("_gens", [])]
out["score"] = sc
out["wall_seconds"] = round(time.time() - t0, 1)
print(f"  status {out['status']} kernel {out.get('kernel')} filter {out.get('filter')}", flush=True)
print(f"  score matched {sc.get('matched')} of {sc.get('planted_atoms')}, bijection "
      f"{sc.get('bijection')}, {out['wall_seconds']} s", flush=True)
(ROOT / "data" / f"{tag}_w3e_deg1_g{mg}.json").write_text(json.dumps(out, default=str, indent=1))
