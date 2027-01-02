#!/usr/bin/env python3
import json, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from pencil import ann12
ROOT = Path(__file__).resolve().parent.parent
SCRATCH = ROOT / ".build_cache" / "scratch"; SCRATCH.mkdir(parents=True, exist_ok=True)
for t in sys.argv[1:]:
    inst = json.loads((ROOT / "data" / f"{t}.json").read_text()); p = inst["blind"]["p"]
    t0 = time.time()
    m = ann12(inst["blind"]["F1"], inst["blind"]["P_target"], p, str(SCRATCH / f"{t}.r.ann12"),
              max_gens=40, stale_limit=16)
    if m.get("status") != "OK":
        print(t, "FAIL", str(m)[:200]); continue
    print(f"[{t}] hrank {m['hessian_rank']} cond_rank {m['cond_rank']}/{m['r12']} "
          f"gens_used {m['gens_used']} dim N' {m['nprime_dim']} atoms {inst['meta'].get('atoms')} "
          f"({time.time()-t0:.1f}s)", flush=True)
